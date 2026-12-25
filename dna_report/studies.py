"""Look up published study links for one AncestryDNA file.

These are weak links seen in groups of people, not findings about one person.
The databases are only read. A variant is used only when its rsid, position and
letters agree with the rsID identity table.
"""

from __future__ import annotations

import json
import math
import re
import sqlite3
from collections import Counter
from pathlib import Path

DATABASES = ("gwas.sqlite", "snpedia.sqlite", "rsid_identity.sqlite")
P_LIMIT = 5e-8
TOP_VARIANTS = 5
MIN_MAGNITUDE = 2
# Study letters are common ones. A rarer spare letter at the same place must not make a match unclear.
SPARE_LETTER = 0.005
FREQUENCIES = "gwas_genome_af.sqlite"  # optional: without it more matches stay unclear
MISCALL = re.compile(r"\bmis-?call", re.I)
MAX_NOTES = 500
MAX_JSON = 2_900_000
BASES = frozenset("ACGT")
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
# GWAS Catalog's plain ratio interval, "[1.02-1.05]". Betas carry units or a direction.
_NUMBER = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
RATIO_CI = re.compile(rf"^\[\s*({_NUMBER})\s*[-\u2013]\s*({_NUMBER})\s*\]$")
# Topics this report never shows: intelligence, education, income, sexuality,
# personality and criminality.
BLOCKED = re.compile(
    r"intelligen|\biq\b|wechsler|cognition|cognitive (?:abilit|performance|function|trait|processing|aspect|measure)"
    r"|congitive|neurocogni|memory (?:performance|abilit|task)|working memory|in memory and attention"
    r"|crystalli[sz]ed|fluid reasoning|vocabulary|verbal|semantic fluency|spatial processing|social science"
    r"|processing speed|reading|spelling|phonolog|morphological awareness|language abilit|math"
    r"|educat|school|academic|qualification"
    r"|income|socio.?economic|social class|townsend|(?:social|material) deprivation|occupational attainment"
    r"|sexual(?! dysfunction| dimorphism|ly transmitted)|same.sex|\bgay\b|lesbian|bisexual"
    r"|personalit|neurotic|neurocitic|extr[ao]ver|introver|agreeable|conscientious|openness|temperament"
    r"|impulsiv|novelty.seeking|sensation.seeking|harm avoidance|reward dependence|risk.taking"
    r"|risk tolerance|adventurous|empath|optimis|warrior|worrier"
    r"|crimin|violen|delinquen|incarcerat|antisocial|anti-social|psychopath|conduct disorder|externali[sz]"
    r"|aggression|aggressive behavio",
    re.I)
SOURCES = [
    {"title": "NHGRI-EBI GWAS Catalog", "url": "https://www.ebi.ac.uk/gwas/"},
    {"title": "SNPedia (community-written, CC BY-NC-SA 3.0 US)", "url": "https://www.snpedia.com/"},
]


def _empty(status: str, reason: str) -> dict:
    return {"status": status, "reason": reason, "traits": [], "notes": [],
            "counts": {"matched": 0, "unclear": 0, "left_out": 0, "traits_total": 0, "notes_total": 0},
            "sources": SOURCES}


def _open(path: Path) -> sqlite3.Connection:
    return sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro", uri=True)


def analyze(rows: list[tuple[str, str, int, str, str]], data: Path) -> dict:
    missing = [n for n in DATABASES if not (data / n).is_file()]
    if missing:
        return _empty("unknown", f"Missing databases: {', '.join(missing)}. Study links are unknown.")
    opened: list[sqlite3.Connection] = []
    try:
        for name in DATABASES:
            opened.append(_open(data / name))
        return _analyze(rows, *opened, data / FREQUENCIES)
    except sqlite3.Error as error:
        return _empty("unknown", f"A study database could not be read ({error}). Study links are unknown.")
    finally:
        for db in opened:
            db.close()


def _chip(rows) -> dict[str, tuple[str, int, str, str] | None]:
    """Readable single-letter calls by rsid. Conflicting repeats are dropped."""
    chip: dict[str, tuple[str, int, str, str] | None] = {}
    for rsid, chrom, pos, a1, a2 in rows:
        call = (chrom, pos, a1, a2)
        if rsid in chip and chip[rsid] != call:
            chip[rsid] = None
        else:
            chip[rsid] = call
    return {r: c for r, c in chip.items() if c and c[2] in BASES and c[3] in BASES}


def _verified(db: sqlite3.Connection, chip: dict, wanted: list[str]) -> dict[str, frozenset[str]]:
    """The letters possible at each rsid whose position and call match the identity table."""
    letters: dict[str, set[str]] = {}
    for start in range(0, len(wanted), 900):
        chunk = wanted[start:start + 900]
        query = ("SELECT rsid, chrom, pos37, ref37, alt37 FROM rsid_identity "
                 f"WHERE rsid IN ({','.join('?' * len(chunk))})")
        for rsid, chrom, pos, ref, alt in db.execute(query, chunk):
            # Single-letter changes only: a chip letter cannot describe an insertion or deletion.
            if (chrom, pos) == chip[rsid][:2] and ref in BASES and alt in BASES:
                letters.setdefault(rsid, set()).update((ref, alt))
    return {r: frozenset(s) for r, s in letters.items() if {chip[r][2], chip[r][3]} <= s}


def _common(identity: sqlite3.Connection, path: Path, sites: dict[str, frozenset[str]]) -> dict[str, frozenset[str]]:
    """Each site without its rare spare letters, where gnomAD genome frequencies are known."""
    if not path.is_file():
        return sites
    crowded = sorted(r for r, letters in sites.items() if len(letters) > 2)
    out, db = dict(sites), _open(path)
    try:
        for start in range(0, len(crowded), 900):
            chunk = crowded[start:start + 900]
            known: dict[str, dict[str, float | None]] = {}
            refs: dict[str, str] = {}
            for rsid, ref, alt, chrom, pos, ref38, alt38 in identity.execute(
                    "SELECT rsid, ref37, alt37, chrom, pos38, ref38, alt38 FROM rsid_identity "
                    f"WHERE rsid IN ({','.join('?' * len(chunk))})", chunk):
                if ref not in BASES or alt not in BASES:
                    continue
                refs[rsid] = ref
                found = db.execute("SELECT MAX(COALESCE(af, 0), COALESCE(max_group_af, 0)) FROM gwas_genome_af "
                                   "WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?",
                                   (chrom, pos, ref38, alt38)).fetchone()
                known.setdefault(rsid, {})[alt] = found[0] if found else None
            for rsid, letters in known.items():
                common = {a for a, f in letters.items() if f is not None and f >= SPARE_LETTER}
                if common:  # none known: keep every letter, so the match stays unclear
                    out[rsid] = frozenset({refs[rsid], *common})
    finally:
        db.close()
    return out


def known_miscalls(rows, data: Path) -> dict[str, str]:
    """rsid -> SNPedia's note, where it says this exact result is a known AncestryDNA chip error."""
    if any(not (data / n).is_file() for n in ("snpedia.sqlite", "rsid_identity.sqlite")):
        return {}
    chip, community, identity = _chip(rows), _open(data / "snpedia.sqlite"), _open(data / "rsid_identity.sqlite")
    try:
        entries = [e for e in community.execute(
            "SELECT rsid, allele1, allele2, orientation, summary FROM snpedia_genotypes WHERE summary LIKE '%miscall%'")
            if e[0] in chip and MISCALL.search(e[4]) and re.search(r"ancestry|microarray", e[4], re.I)]
        sites = _verified(identity, chip, sorted({e[0] for e in entries}))
        out = {}
        for rsid, x, y, orientation, summary in entries:
            orientation = (orientation or "").strip().lower()
            if rsid not in sites or x not in BASES or y not in BASES or orientation not in ("plus", "minus"):
                continue
            if orientation == "minus":
                x, y = COMPLEMENT[x], COMPLEMENT[y]
            if sorted((x, y)) == sorted(chip[rsid][2:]):
                out[rsid] = summary[:300]
        return out
    finally:
        community.close()
        identity.close()


def _forward(listed: str | None, site: frozenset[str]) -> tuple[str | None, bool]:
    """(the study's letter on the forward strand, was it flipped). None if it cannot be told."""
    if listed not in BASES:
        return None, False
    other = COMPLEMENT[listed]
    if (listed in site) == (other in site):
        return None, False
    return (listed, False) if listed in site else (other, True)


def _effect(or_beta: float | None, ci_text: str | None) -> tuple[str, float | None, str | None]:
    """(direction, odds ratio, text), claiming a direction only when the study states one."""
    text = (ci_text or "").strip()
    if or_beta is None or not math.isfinite(or_beta):
        return "unclear", None, None
    interval = RATIO_CI.match(text)
    if interval:
        low, high = float(interval[1]), float(interval[2])
        if or_beta <= 0 or or_beta == 1 or low <= 1 <= high:
            return "unclear", None, None
        direction = "raises" if or_beta > 1 else "lowers"
        return direction, or_beta, f"Odds ratio {or_beta:g} {text} in the study"
    up, down = "increase" in text.lower(), "decrease" in text.lower()
    if up == down or or_beta == 0:
        return "unclear", None, None
    unit = text.split("]", 1)[-1].strip()
    return "raises" if up else "lowers", None, f"Beta {abs(or_beta):g} {unit} in the study"


def _strength(p: float | None, mlog: float | None) -> float:
    if mlog is not None:
        return mlog
    return -math.log10(p) if p else 0.0


def _settle(variant: dict, claims) -> dict:
    """Drop the direction when two studies of one variant and trait point opposite ways."""
    # One letter with both directions, or two letters with the same one.
    if any((a == b) != (x == y) for a, x in claims for b, y in claims):
        return {**variant, "direction": "unclear", "odds_ratio": None,
                "effect_text": "Studies disagree about the direction."}
    return variant


def _analyze(rows, gwas, snpedia, identity, frequencies: Path) -> dict:
    chip = _chip(rows)
    associations = []
    query = ("SELECT rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, ci_text, gene, pubmed_id, "
             "trait_category, mapped_trait_uri FROM gwas_associations "
             "WHERE p_value <= ? OR (p_value IS NULL AND pvalue_mlog >= ?)")
    for row in gwas.execute(query, (P_LIMIT, -math.log10(P_LIMIT))):
        if row[0] in chip:
            associations.append(row)
    community = [r for r in snpedia.execute(
        "SELECT rsid, allele1, allele2, magnitude, repute, summary, gene, orientation "
        "FROM snpedia_genotypes WHERE magnitude >= ?", (MIN_MAGNITUDE,)) if r[0] in chip]
    sites = _verified(identity, chip, sorted({a[0] for a in associations} | {r[0] for r in community}))
    common = _common(identity, frequencies, sites)

    # Which letters some study reports with an odds ratio above 1, to catch disagreement.
    votes: dict[tuple[str, str, str], set[str]] = {}
    for rsid, kind, value, allele, count in gwas.execute(
            "SELECT rsid, group_kind, group_value, risk_allele, odds_raising_count FROM gwas_direction_votes"):
        if count > 0 and rsid in sites:
            letter = _forward(allele, common[rsid])[0]
            if letter:
                votes.setdefault((rsid, kind, value), set()).add(letter)

    matched: set[str] = set()
    readable: set[str] = set()
    left_out = 0
    blocked: dict[str, bool] = {}
    traits: dict[str, dict] = {}
    for rsid, listed, trait, p, mlog, or_beta, ci_text, gene, pubmed, category, uri in associations:
        if rsid not in sites:
            continue
        if trait not in blocked:
            blocked[trait] = bool(BLOCKED.search(trait))
        if blocked[trait]:
            left_out += 1
            continue
        matched.add(rsid)
        chrom, _, a1, a2 = chip[rsid]
        letter, flipped = _forward(listed, common[rsid])
        direction, odds, text, copies = "unclear", None, None, None
        if letter is not None:
            readable.add(rsid)
            direction, odds, text = _effect(or_beta, ci_text)
            raising = votes.get((rsid, "uri", uri) if uri else (rsid, "trait", trait), set())
            if (direction == "raises" and raising - {letter}) or (direction == "lowers" and letter in raising):
                direction, odds, text = "unclear", None, "Studies disagree about the direction."
            if chrom not in ("X", "Y", "MT"):  # one or two copies depends on sex, which is not guessed
                copies = (a1 == letter) + (a2 == letter)
        entry = traits.setdefault(trait, {"category": category, "studies": set(), "variants": {}, "claims": {}})
        entry["studies"].add(pubmed)
        if direction != "unclear":
            entry["claims"].setdefault(rsid, set()).add((letter, direction))
        variant = {"rsid": rsid, "gene": gene, "genotype": a1 + a2, "letter": letter or listed,
                   "copies": copies, "direction": direction, "odds_ratio": odds, "effect_text": text,
                   "p_value": p, "pubmed_id": pubmed, "strand_flipped": flipped}
        rank = (letter is not None, _strength(p, mlog))
        if rsid not in entry["variants"] or rank > entry["variants"][rsid][0]:
            entry["variants"][rsid] = (rank, variant)

    unclear = matched - readable  # study links where no study's letter could be placed
    notes, notes_left_out, no_orientation = _notes(community, chip, sites)
    matched.update(n["rsid"] for n in notes)
    notes_total = len(notes)
    notes = notes[:MAX_NOTES]

    # Traits with a readable letter first, then those with the most studies behind them.
    order = sorted(traits.items(), key=lambda t: (
        not any(rank[0] for rank, _ in t[1]["variants"].values()), -len(t[1]["studies"]),
        -len(t[1]["variants"]), t[0]))
    room = MAX_JSON - len(json.dumps(notes))
    kept_traits = []
    for trait, entry in order:
        top = sorted(entry["variants"].values(), key=lambda v: (
            v[1]["direction"] == "unclear", not v[0][0], -v[0][1], v[1]["rsid"]))[:TOP_VARIANTS]
        item = {"trait": trait, "category": entry["category"], "studies": len(entry["studies"]),
                "variants_total": len(entry["variants"]), "weak_evidence": True,
                "variants": [_settle(v, entry["claims"].get(v["rsid"], ())) for _, v in top]}
        room -= len(json.dumps(item)) + 2
        if room < 0:
            break
        kept_traits.append(item)

    reason = (
        "These are weak links seen in large groups of people. They do not say what will happen to you. "
        f"Only results with p of 5e-8 or smaller are listed. Each trait shows at most {TOP_VARIANTS} variants, clear ones first. "
        f"{len(kept_traits)} of {len(traits)} traits are shown, those with the most studies first; "
        f"{len(traits) - len(kept_traits)} were cut to keep the report small. "
        f"{len(notes)} of {notes_total} community notes of magnitude {MIN_MAGNITUDE} or more are shown. "
        f"{no_orientation} community entries were skipped because their strand is not stated. "
        "Rows that were not read, are insertion/deletion codes or do not match the identity table were not used."
    )
    return {"status": "ready", "reason": reason, "traits": kept_traits, "notes": notes,
            "counts": {"matched": len(matched), "unclear": len(unclear), "left_out": left_out + notes_left_out,
                       "traits_total": len(traits), "notes_total": notes_total},
            "sources": SOURCES}


def _notes(community, chip, sites) -> tuple[list[dict], int, int]:
    """SNPedia entries for the genotype in the file, highest magnitude first."""
    found: dict[str, dict] = {}
    left_out: Counter[tuple] = Counter()
    no_orientation = 0
    for rsid, x, y, magnitude, repute, summary, gene, orientation in community:
        if rsid not in sites or x not in BASES or y not in BASES or not summary:
            continue
        orientation = (orientation or "").strip().lower()
        if orientation not in ("plus", "minus"):
            no_orientation += 1
            continue
        if orientation == "minus":
            x, y = COMPLEMENT[x], COMPLEMENT[y]
        a1, a2 = chip[rsid][2:]
        if sorted((x, y)) != sorted((a1, a2)):
            continue
        if BLOCKED.search(summary):
            left_out[rsid, summary] += 1
            continue
        if rsid not in found or magnitude > found[rsid]["magnitude"]:
            found[rsid] = {"rsid": rsid, "gene": gene, "genotype": a1 + a2, "summary": summary[:300],
                           "magnitude": magnitude, "repute": repute or None,
                           "url": f"https://www.snpedia.com/index.php/{rsid.capitalize()}",
                           "community_written": True, "weak_evidence": True,
                           "possible_chip_error": bool(MISCALL.search(summary))}
    notes = sorted(found.values(), key=lambda n: (-n["magnitude"], n["rsid"]))
    return notes, len(left_out), no_orientation
