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


def _finding(a: dict, label: str, reason: str, significance: str, copies: int | None,
             codes: list[str], frequency: float | None, status: str | None) -> dict:
    trust, why = labels.reliability(frequency)
    rsid = a["rsid"] or None
    page = "clinvar/?term=" if a["source"] == "clinvar" else "snp/"
    return {
        "id": "-".join(str(x) for x in (a["source"], rsid or a["position"], a["alt"], a.get("_n", 0))),
        "rsid": rsid, "gene": a["gene"] or None,
        "chromosome": a["chromosome"], "position": a["position"],
        "condition": (a["condition"] or a["trait"] or a["description"] or None),
        "genotype": a["genotype_match"] or None, "copies": copies, "inheritance": codes,
        "label": label, "label_reason": reason,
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
          clingen: labels.Inheritance, clingen_date: str | None, acmg: frozenset[str]) -> dict:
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
        a["condition"] = "; ".join(dict.fromkeys(r["condition"] for r in rows if r["condition"]))
        codes = (entry or {}).get("inheritance") or labels.inheritance_for(a["gene"], a["condition"], clingen)
        frequency = next((f for f in (a["allele_frequency"], a["clinvar_allele_af"]) if f is not None), None)
        if harmful(site, rows):
            label, reason = labels.disease_label(
                a["zygosity"], a["chromosome"], codes, in_acmg=a["gene"].upper() in acmg,
                other_variant_in_gene=len(in_gene[a["gene"]]) > 1)
        elif "drug response" in sig.replace("_", " ").lower():
            label, reason = "drug_response", "ClinVar links this variant to how a medicine works."
        else:
            label, reason = "unclear", "ClinVar does not clearly call this variant harmful."
        findings.append(_finding(a, label, reason, sig, _copies(a), codes, frequency,
                                 a["aggregate_review_status"] or a["review_status"]))
    for n, a in enumerate(other):
        drug = a["source"] == "pharmgkb"
        findings.append(_finding(
            {**a, "_n": n}, "drug_response" if drug else "trait",
            "May affect how a medicine works. Do not change a medicine because of this." if drug
            else "Found in large group studies. It says little about one person.",
            a["significance"], _copies(a), [], a["allele_frequency"], None))
    findings.sort(key=lambda f: (ORDER.index(f["label"]), -(f["stars"] or 0), f["gene"] or "", f["id"]))

    sources = [{"name": s["display_name"], "version": s["version"], "used": s["state"] == "used"}
               for s in allelix["sources"]]
    sources.append({"name": "ClinGen", "version": clingen_date, "used": True})
    notices = [{"code": w["code"], "message": w["message"], "count": w["count"]} for w in allelix["report_warnings"]]
    hidden = allelix["clinvar"]
    for code, count, text in (
        ("clinvar_scored_down", hidden["pathogenic_rows_scored_down"] + hidden["common_allele_rows_scored_down"],
         "ClinVar entries calling a variant harmful were ranked lower because other evidence disagrees. Some may not be listed."),
        ("clinvar_unrecognised", hidden["unrecognised_rows_hidden"],
         "ClinVar entries used wording this tool does not know, so they are not listed."),
    ):
        if count:
            notices.append({"code": code, "message": text, "count": count})
    not_checked = [
        {"rsid": u["rsid"], "gene": u["gene"], "name": u.get("name"), "reason": u["reason"],
         "message": u.get("message") or u.get("note")}
        for u in [*allelix["high_value_unchecked"], *allelix["high_value_no_calls"]]]
    return {
        "schema_version": 1, "is_synthetic": scan.is_synthetic,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "input": {"format": "ancestrydna", "build": allelix["input"]["build"], "total": scan.total,
                  "not_read": scan.not_read, "indel_calls": scan.indel_calls},
        "sources": sources, "findings": findings, "notices": notices, "not_checked": not_checked,
        "checked_variants": [ancestry.check(v, scan.calls.get(v["rsid"])) for v in checked],
    }


def render(template: str, report: dict) -> str:
    """Put the report in the page. Escaping stops data from becoming HTML."""
    data = json.dumps(report, ensure_ascii=True, allow_nan=False)
    data = data.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
    page, tags = TEMPLATE_TAG.subn(lambda m: m[1] + data + m[3], template)
    page, heads = re.subn(r"<head[^>]*>", lambda m: m[0] + CSP, page, count=1, flags=re.I)
    if tags != 1 or heads != 1:
        raise ValueError('ui/index.html needs one <head> and one <script id="report-data"> tag.')
    return page
