"""Rules for carrier or at-risk labels, stars and chip reliability."""

from __future__ import annotations

import csv
import re
from pathlib import Path

COMMON = 0.01  # Weedon et al., BMJ 2021 (doi:10.1136/bmj.n214) calls above 1 in 100 common
STRONG = {"Definitive", "Strong", "Moderate"}
ONE_COPY = {"AD", "SD"}

# https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, multiple submitters": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, single submitter": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "no classifications from unflagged records": 0,
    "no classification for the single variant": 0,
}

Inheritance = dict[str, list[tuple[str, str]]]


def stars(review_status: str | None) -> int | None:
    """0 to 4, or None for a status ClinVar does not define. Never a guess."""
    return STARS.get(" ".join((review_status or "").replace("_", " ").lower().split()))


def words(text: str) -> str:
    return " ".join(re.findall(r"[a-z0-9]+", text.lower()))


def load_clingen(path: Path) -> Inheritance:
    """Gene -> [(disease, inheritance code)], well-supported links only."""
    rows = list(csv.reader(path.read_text("utf-8").splitlines()))
    head = next((r for r in rows if r and r[0] == "GENE SYMBOL"), None)
    if head is None or not {"DISEASE LABEL", "MOI", "CLASSIFICATION"} <= set(head):
        raise ValueError("The ClinGen file does not have the expected columns.")
    disease, moi, level = (head.index(c) for c in ("DISEASE LABEL", "MOI", "CLASSIFICATION"))
    out: Inheritance = {}
    for r in rows:
        if len(r) == len(head) and r[level] in STRONG:
            out.setdefault(r[0], []).append((r[disease], r[moi]))
    return out


def inheritance_for(gene: str, condition: str, clingen: Inheritance) -> list[str]:
    """Codes for the named conditions, or every code for the gene if any name is unmatched."""
    links = clingen.get(gene, [])
    named = {words(c) for c in re.split(r"[|;]", condition)} - {"", "not provided", "not specified"}
    matched = {words(disease) for disease, _ in links} & named
    settled = bool(named) and matched == named
    return sorted({code for disease, code in links if not settled or words(disease) in named})


def is_pathogenic(significance: str) -> bool:
    first = re.split(r"[/|;,]", significance.replace("_", " ").strip().lower())[0].strip()
    return first in {"pathogenic", "likely pathogenic"}


def is_uncertain(significance: str) -> bool:
    return significance.replace("_", " ").strip().lower().startswith("uncertain")


def disease_label(zygosity: str, chromosome: str, inheritance: list[str], *,
                  in_acmg: bool, other_variant_in_gene: bool) -> tuple[str, str]:
    """Label and plain reason for a variant ClinVar calls (likely) pathogenic."""
    codes = set(inheritance)
    if zygosity not in {"heterozygous", "homozygous", "hemizygous"}:
        return "unclear", "The chip read only part of this position."
    if chromosome == "MT":
        return "possible_at_risk", "Mitochondrial variant. Its effect depends on how many cells carry it, which a chip cannot show."
    if chromosome == "X" and zygosity != "heterozygous":
        return "possible_at_risk", "Every X copy the chip read has this variant."
    if "XL" in codes and not codes & ONE_COPY:
        # ClinGen's XL code does not say whether one copy is enough.
        return ("possible_at_risk" if in_acmg else "unclear"), (
            "One of two X copies. Some people with one copy have symptoms and others do not.")
    if zygosity == "homozygous":
        return "possible_at_risk", "Two copies found."
    if not codes & (ONE_COPY | {"AR"}):
        return "unclear", "One copy found. How this condition is inherited is not known here."
    if codes & ONE_COPY and "AR" not in codes:
        return "possible_at_risk", "One copy found. For this condition, one copy can be enough."
    if codes & ONE_COPY:
        if in_acmg:
            return "possible_at_risk", "One copy found. This gene has both one-copy and two-copy conditions, and it is on the ACMG list of genes worth acting on."
        return "unclear", "One copy found. This gene has both one-copy and two-copy conditions."
    if other_variant_in_gene:
        return "unclear", "Two different variants found in this gene. A chip cannot tell whether they affect one copy or both."
    return "possible_carrier", "One copy found. This condition usually needs two."


def reliability(frequency: float | None) -> tuple[str, str]:
    if frequency is None:
        return "unknown", "How common this variant is could not be checked. Treat the chip reading as unconfirmed."
    if frequency < COMMON:
        return "low", "Fewer than 1 in 100 copies have this variant. DNA chips are often wrong about rare variants."
    return "higher", "Common enough for DNA chips to usually read well."
