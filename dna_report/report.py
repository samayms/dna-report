"""Join allelix's results with our labels into the JSON the UI reads."""

from __future__ import annotations

import json
import re
from datetime import datetime, timezone

from . import ancestry, labels

ALLELIX_SCHEMA = "19"
TEMPLATE_TAG = re.compile(
    r'(<script\b(?=[^>]*\bid="report-data")[^>]*>)(.*?)(</script>)', re.S | re.I)
# The browser itself refuses every outside request, whatever the template contains.
CSP = ("<meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; "
       "style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data:; font-src data:; "
       "base-uri 'none'; form-action 'none'\">")
ORDER = ["possible_at_risk", "possible_carrier", "unclear", "drug_response", "trait"]


class BadAllelixReport(Exception):
    """Allelix's output is not the version this tool was tested with."""


def _site(a: dict) -> tuple:
    return a["chromosome"], a["position"], a["ref"], a["alt"], a["rsid"]


def _gene(names: str) -> str:
    """ClinVar adds unnamed LOC regions to some genes ("HBB;LOC106099062"). Drop them."""
    parts = [g for g in (names or "").split(";") if g]
    return ";".join([g for g in parts if not re.fullmatch(r"LOC\d+", g)] or parts)


def _join(names) -> str:
    skip = {"not provided", "not specified", "see cases", ""}
    parts = [p.strip() for n in names for p in (n or "").split(";")]
    return "; ".join(dict.fromkeys(p for p in parts if p.lower() not in skip))


def _drug(description: str) -> str:
    """The medicine in "ClinPGx: warfarin \u2014 text"."""
    return description.removeprefix("ClinPGx: ").split(" \u2014 ")[0]


def _level(a: dict) -> str:
    return a["significance"].removeprefix("pharmgkb_loe_").upper()


def _finding(a: dict, label: str, reason: str, significance: str, copies: int | None,
             codes: list[str], frequency: float | None, status: str | None, weak: bool) -> dict:
    trust, why = labels.reliability(frequency)
    rsid = a["rsid"] or None
    page = "clinvar/?term=" if a["source"] == "clinvar" else "snp/"
    return {
        "id": "-".join(str(x) for x in (a["source"], rsid or a["position"], a["alt"])),
        "rsid": rsid, "gene": a["gene"] or None,
        "chromosome": a["chromosome"], "position": a["position"],
        "condition": a["condition"] or None, "details": a.get("details", []),
        "genotype": a["genotype_match"] or None, "copies": copies, "inheritance": codes,
        "label": label, "label_reason": reason, "weak": weak,
        "source": {"clinvar": "ClinVar", "pharmgkb": "ClinPGx", "gwas": "GWAS Catalog"}.get(a["source"], a["source"]),
        "significance": significance or None,
        "stars": labels.stars(status) if a["source"] == "clinvar" else None,
        "review_status": status or None,
        "population_frequency": frequency, "reliability": trust, "reliability_reason": why,
        "url": f"https://www.ncbi.nlm.nih.gov/{page}{rsid}" if rsid else None,
    }


def _copies(a: dict) -> int | None:
    if a["chromosome"] in {"X", "Y", "MT"}:
        return None
    return {"heterozygous": 1, "homozygous": 2}.get(a["zygosity"])


def build(allelix: dict, scan: ancestry.Scan, checked: list[dict],
          clingen: labels.Inheritance, clingen_date: str | None, acmg: frozenset[str],
          risk_frequency: dict[str, float] | None = None) -> dict:
    if str(allelix.get("schema_version")) != ALLELIX_SCHEMA:
        raise BadAllelixReport(f"Expected allelix report version {ALLELIX_SCHEMA}, got {allelix.get('schema_version')}.")
    if allelix["input"]["total_variants"] != scan.total:
        raise BadAllelixReport("Allelix and this tool read a different number of rows.")

    if not any(s["name"] == "clinvar" and s["state"] == "used" for s in allelix["sources"]):
        raise BadAllelixReport("ClinVar was not used, so a report would look falsely clean. Run the update command.")

    known = {(v["rsid"], v["risk"]): v for v in checked if v["risk"]}
    clinvar: dict[tuple, list[dict]] = {}
    other: list[dict] = []
    for a in allelix["annotations"]:
        a = {**a, "gene": _gene(a["gene"])}
        clinvar.setdefault(_site(a), []).append(a) if a["source"] == "clinvar" else other.append(a)

    def significance(rows: list[dict]) -> str:
        return rows[0]["clinvar_aggregate"] or rows[0]["significance"].removeprefix("clinvar_")

    def harmful(site: tuple, rows: list[dict]) -> bool:
        entry = known.get((site[4], site[3]))
        return labels.is_pathogenic(significance(rows)) or bool(entry and entry["kind"] == "disease")

    in_gene: dict[str, set[tuple]] = {}
    for site, rows in clinvar.items():
        if harmful(site, rows):
            in_gene.setdefault(rows[0]["gene"], set()).add(site)

    findings = []
    for site, rows in clinvar.items():
        rows.sort(key=lambda r: -r["magnitude"])
        a, sig = dict(rows[0]), significance(rows)
        entry = known.get((site[4], site[3]))
        a["condition"] = _join(r["condition"] for r in rows)
        codes = (entry or {}).get("inheritance") or labels.inheritance_for(a["gene"], a["condition"], clingen)
        frequency = next((f for f in (a["allele_frequency"], a["clinvar_allele_af"]) if f is not None), None)
        if frequency is None and entry:
            frequency = (risk_frequency or {}).get(site[4])
        status = a["aggregate_review_status"] or a["review_status"]
        single = [r for r in rows if labels.is_pathogenic(r["significance"].removeprefix("clinvar_"))]
        if harmful(site, rows) and single and not labels.is_pathogenic(sig):
            # The overall entry is about something else, so its stars do not cover "harmful".
            sig = f"Pathogenic in individual entries. Overall entry: {sig}"
            status = max((r["review_status"] for r in single), key=lambda s: labels.stars(s) or 0)
        if harmful(site, rows):
            label, reason = labels.disease_label(
                a["zygosity"], a["chromosome"], codes, in_acmg=a["gene"].upper() in acmg,
                other_variant_in_gene=len(in_gene[a["gene"]]) > 1)
        elif "drug response" in sig.replace("_", " ").lower():
            label, reason = "drug_response", "ClinVar links this variant to how a medicine works."
        else:
            label, reason = "unclear", "ClinVar does not clearly call this variant harmful."
        if harmful(site, rows) and "low penetrance" in sig.lower():
            reason += " Some or all entries call it low penetrance: most people with it never get the condition."
        # Uncertain or unreviewed, and never called harmful. Conflicting entries stay with the main results.
        weak = label == "unclear" and not harmful(site, rows) and (
            labels.is_uncertain(sig) or not labels.stars(status))
        findings.append(_finding(a, label, reason, sig, _copies(a), codes, frequency, status, weak))
    groups: dict[tuple, list[dict]] = {}
    # Level 4 means the evidence does not support the link: https://www.clinpgx.org/page/clinAnnLevels
    unsupported = [a for a in other if a["source"] == "pharmgkb" and _level(a) == "4"]
    for a in other:
        if a in unsupported:
            continue
        groups.setdefault((a["source"], *_site(a)), []).append(a)
    for rows in groups.values():
        a, drug = dict(rows[0]), rows[0]["source"] == "pharmgkb"
        if drug:
            a["condition"] = _join(_drug(r["description"]) for r in rows)
            a["details"] = list(dict.fromkeys(r["description"].removeprefix("ClinPGx: ") for r in rows))
            level = min(_level(r) for r in rows)
            a["significance"] = f"Best evidence level: {level}"
        else:
            a["condition"] = _join(r["trait"] or r["condition"] for r in rows)
            a["significance"] = "Linked in group studies"
        findings.append(_finding(
            a, "drug_response" if drug else "trait",
            "May affect how a medicine works. Do not change a medicine because of this." if drug
            else "Found in large group studies. It says little about one person.",
            a["significance"], _copies(a), [], a["allele_frequency"], None, not drug or level[:1] not in "12"))
    findings.sort(key=lambda f: (ORDER.index(f["label"]), f["weak"], -(f["stars"] or 0), f["gene"] or "", f["id"]))

    sources = [{"name": s["display_name"], "version": s["version"], "used": s["state"] == "used"}
               for s in allelix["sources"]]
    sources.append({"name": "ClinGen", "version": clingen_date, "used": True})
    # Allelix's own text for this one lists every position, which can be thousands.
    short = {"di_calls_not_checked": "Insertion/deletion results at important positions could not be checked. Every one of them is unknown."}
    notices = [{"code": w["code"], "message": short.get(w["code"], w["message"]), "count": w["count"]}
               for w in allelix["report_warnings"]]
    hidden = allelix["clinvar"]
    for code, count, text in (
        ("clinvar_scored_down", hidden["pathogenic_rows_scored_down"] + hidden["common_allele_rows_scored_down"],
         "ClinVar entries calling a variant harmful were ranked lower because other evidence disagrees. Some may not be listed."),
        ("clinvar_unrecognised", hidden["unrecognised_rows_hidden"],
         "ClinVar entries used wording this tool does not know, so they are not listed."),
        ("drug_links_unsupported", len(unsupported),
         "Drug entries were left out because ClinPGx says the evidence does not support them."),
    ):
        if count:
            notices.append({"code": code, "message": text, "count": count})
    not_checked = [
        {"rsid": u["rsid"], "gene": u["gene"], "name": u.get("name") or None, "reason": u["reason"] or "no_call",
         "message": u.get("message") or f"Not read by the chip. The result is unknown. {u.get('note') or ''}".strip()}
        for u in [*allelix["high_value_unchecked"], *allelix["high_value_no_calls"]]]
    return {
        "schema_version": 1, "is_synthetic": scan.is_synthetic,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "input": {"format": "ancestrydna", "build": allelix["input"]["build"], "total": scan.total,
                  "not_read": scan.not_read, "indel_calls": scan.indel_calls},
        "sources": sources, "findings": findings, "notices": notices, "not_checked": not_checked,
        "checked_variants": [ancestry.check(v, scan.calls.get(v["rsid"])) for v in checked],
    }


def flag_miscalls(findings: list[dict], notes: dict[str, str]) -> None:
    """Mark findings whose exact result is a reported AncestryDNA chip error."""
    for f in findings:
        note = notes.get(f["rsid"])
        f["known_chip_error"] = note
        if note:
            f["reliability"] = "low"
            f["reliability_reason"] = ("SNPedia, a community site, lists this exact result as a possible AncestryDNA "
                                       "chip error. Do not rely on it without a clinical lab test.")


def render(template: str, report: dict) -> str:
    """Put the report in the page. Escaping stops data from becoming HTML."""
    data = json.dumps(report, ensure_ascii=True, allow_nan=False)
    data = data.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
    page, tags = TEMPLATE_TAG.subn(lambda m: m[1] + data + m[3], template)
    page, heads = re.subn(r"<head[^>]*>", lambda m: m[0] + CSP, page, count=1, flags=re.I)
    if tags != 1 or heads != 1:
        raise ValueError('ui/index.html needs one <head> and one <script id="report-data"> tag.')
    return page
