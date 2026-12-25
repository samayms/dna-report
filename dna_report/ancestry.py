"""Read an AncestryDNA file. Results stay in memory and are never written from here.

Error messages here never include genotypes.
"""

from __future__ import annotations

import io
import json
import zipfile
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

from .fake import MARKER

COLUMNS = ["rsid", "chromosome", "position", "allele1", "allele2"]
CHROMOSOMES = {"23": "X", "24": "Y", "25": "X", "26": "MT"}


class BadFile(Exception):
    """The file is not an AncestryDNA file this tool can read."""


@dataclass
class Scan:
    is_synthetic: bool = False
    total: int = 0
    not_read: int = 0
    indel_calls: int = 0
    calls: dict[str, set[tuple[str, int, str, str]]] = field(default_factory=dict)
    # Every row as (rsid, chromosome, position, allele1, allele2), in file order.
    # Chromosomes are "1" to "22", "X", "Y" and "MT". "0" means not read.
    rows: list[tuple[str, str, int, str, str]] = field(default_factory=list, repr=False)


def load_checked() -> list[dict]:
    text = resources.files(__package__).joinpath("checked_variants.json").read_text("utf-8")
    return json.loads(text)["variants"]


@contextmanager
def _open(path: Path) -> Iterator[io.TextIOBase]:
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if n.lower().endswith(".txt") and "__MACOSX" not in n]
            if len(names) != 1:
                raise BadFile("The zip must contain exactly one .txt file.")
            with z.open(names[0]) as raw, io.TextIOWrapper(raw, "utf-8-sig") as text:
                yield text
    else:
        with open(path, encoding="utf-8-sig") as text:
            yield text


def scan(path: Path, wanted: set[str]) -> Scan:
    out = Scan()
    header = False
    with _open(path) as lines:
        first = next(lines, "")
        if not first.startswith("#AncestryDNA"):
            raise BadFile("This is not an AncestryDNA raw data file.")
        for number, line in enumerate(lines, start=2):
            line = line.rstrip("\r\n")
            if line.startswith("#"):
                out.is_synthetic |= line == MARKER
                continue
            if not line.strip():
                continue
            parts = line.split("\t")
            if not header:
                if parts != COLUMNS:
                    raise BadFile("The column names are not the ones AncestryDNA uses.")
                header = True
                continue
            if len(parts) != 5 or not parts[2].isdigit():
                raise BadFile(f"Line {number} does not have the expected five columns.")
            rsid, chrom, pos, a1, a2 = parts
            a1, a2 = a1.strip().upper(), a2.strip().upper()
            out.total += 1
            out.not_read += "0" in (a1, a2)
            out.indel_calls += bool({a1, a2} & {"I", "D"})
            call = (CHROMOSOMES.get(chrom, chrom), int(pos), a1, a2)
            out.rows.append((rsid, *call))
            if rsid in wanted:
                out.calls.setdefault(rsid, set()).add(call)
    if not out.total:
        raise BadFile("The file has no DNA results in it.")
    return out


def check(variant: dict, calls: set[tuple[str, int, str, str]] | None) -> dict:
    """One status for one checked variant. An unknown is never called normal."""

    def result(status: str, genotype: str | None, text: str) -> dict:
        note = f" {variant['note']}" if variant["note"] else ""
        return {"rsid": variant["rsid"], "gene": variant["gene"], "name": variant["name"],
                "status": status, "genotype": genotype, "explanation": text + note}

    if not calls:
        return result("not_on_chip", None, "This position is not in the file. The result is unknown.")
    if len(calls) > 1:
        return result("cant_interpret", None, "The file lists this position more than once with different results.")
    chrom, pos, a1, a2 = next(iter(calls))
    genotype = a1 + a2
    if "0" in (a1, a2):
        return result("not_read", None, "The chip could not read this position. The result is unknown.")
    if {a1, a2} & {"I", "D"}:
        return result("cant_interpret", genotype, "The chip reported an insertion/deletion code. "
                      "There is no published key for it, so this is not a normal result.")
    if variant["kind"] == "indel":
        return result("cant_interpret", genotype, "This variant is an insertion or deletion. "
                      "A single letter cannot confirm it or rule it out.")
    if (chrom, pos) != (variant["chromosome"], variant["position"]):
        return result("cant_interpret", genotype, "The position in the file does not match the expected one.")
    if not {a1, a2} <= {variant["normal"], variant["risk"]}:
        return result("cant_interpret", genotype, "The file shows a letter that is not expected here.")
    if variant["risk"] in (a1, a2):
        return result("found", genotype, "The chip reported the variant letter here.")
    return result("normal", genotype, "The chip reported the usual letters here. This covers only this one position.")
