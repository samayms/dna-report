"""Runs of homozygosity (ROH): long stretches where both copies read the same.

Follows the sliding-window method of PLINK 1.9 --homozyg. Settings are cited
next to each one; "our choice" marks the ones no source gave.
"""

from __future__ import annotations

import sqlite3
from bisect import bisect_right
from contextlib import closing
from itertools import accumulate
from pathlib import Path

CEBALLOS = "https://link.springer.com/article/10.1186/s12864-018-4489-0"
PLINK = "https://www.cog-genomics.org/plink/1.9/ibd"
MCQUILLAN = "https://pmc.ncbi.nlm.nih.gov/articles/PMC2556426"
SZPIECH = "https://pmc.ncbi.nlm.nih.gov/articles/PMC3710769"

# Ceballos 2018, Methods (the same values are PLINK 1.9 defaults unless noted).
WINDOW_SNPS = 50          # --homozyg-window-snp
WINDOW_HET = 1            # --homozyg-window-het: tolerates wrong heterozygous calls
WINDOW_MISSING = 5        # --homozyg-window-missing: tolerates unread calls
WINDOW_THRESHOLD = 0.05   # --homozyg-window-threshold
MIN_SNPS = 50             # --homozyg-snp (PLINK default is 100)
MAX_KB_PER_SNP = 50       # --homozyg-density: minimum marker density
MAX_GAP_KB = 1000         # --homozyg-gap: splits at centromeres and other holes
# Ceballos 2018 counts runs longer than 1 Mb (PLINK's --homozyg-kb default is 1000).
MIN_KB = 1000
# Ceballos 2018, Table 2: arrays of at least 300K SNPs detect medium and long runs.
# That counts every marker on the array, so it is checked before rare ones are skipped.
MIN_MARKERS = 300_000
# Our choice: a marker is useful only if its rarer letter is at least this common. Nearly everyone
# has two matching letters at a rare one, and chips pack rare disease markers close together, so
# they would look like identical stretches.
MIN_MINOR_FREQUENCY = 0.05
# Our choice: this many must be left after rare ones are skipped, about one every 28,000 letters.
MIN_USEFUL_MARKERS = 100_000
# Our choice: markers must cover this much of the autosomes, on all 22 of them.
MIN_COVERED_MB = 2300
# Classes follow Ceballos 2018, Table 2 (medium 1-8 Mb, long over 8 Mb). The split
# at 4 Mb is from McQuillan 2008: runs up to 4 Mb are common in outbred people.
CLASSES = (("1 to 4 Mb", 1, 4), ("4 to 8 Mb", 4, 8), ("over 8 Mb", 8, float("inf")))

AUTOSOMES = tuple(str(n) for n in range(1, 23))

MEANING = (
    "These are long stretches where your two copies read the same. Everyone has some short ones. "
    "Long ones can come from parents who share recent ancestors, or from a small or close-knit "
    "community. One file cannot tell which. A long stretch raises the chance of having two copies "
    "of a rare recessive variant, but it does not show that you have one. A chip reads only some "
    "positions, so the ends and lengths are approximate. This is not a diagnosis."
)

CONTEXT = [
    {"text": "In a 2008 study, runs up to 4 Mb were common in people whose parents were shown "
             "by family records to be unrelated.", "url": MCQUILLAN},
    {"text": "In the same study, runs of 1.5 Mb or more covered about 0.3% of the autosomes "
             "(7 to 8 Mb) in its Scottish and European-ancestry comparison groups, and about 2.7% "
             "in children of first or second cousins. Its chip and settings differ from the ones "
             "used here, so compare only roughly.", "url": MCQUILLAN},
    {"text": "From family trees alone, children of first cousins are expected to have matching "
             "copies over 6.25% of the genome on average, with wide variation between people "
             "(standard deviation 2.43%).", "url": MCQUILLAN},
    {"text": "Long runs hold more than their share of the positions with two copies of a "
             "possibly harmful variant.", "url": SZPIECH},
]

SOURCES = [
    {"title": "Ceballos et al. 2018, BMC Genomics: assessing runs of homozygosity, SNP array "
              "and low-coverage whole genome sequence data", "url": CEBALLOS},
    {"title": "PLINK 1.9: runs of homozygosity", "url": PLINK},
    {"title": "McQuillan et al. 2008, Am J Hum Genet: runs of homozygosity in European populations",
     "url": MCQUILLAN},
    {"title": "Szpiech et al. 2013, Am J Hum Genet: long runs of homozygosity are enriched for "
              "deleterious variation", "url": SZPIECH},
]

SETTINGS = {
    "window_snps": WINDOW_SNPS, "window_max_het": WINDOW_HET, "window_max_missing": WINDOW_MISSING,
    "window_threshold": WINDOW_THRESHOLD, "min_snps": MIN_SNPS, "max_kb_per_snp": MAX_KB_PER_SNP,
    "max_gap_kb": MAX_GAP_KB, "min_length_kb": MIN_KB, "min_markers": MIN_MARKERS,
    "min_covered_mb": MIN_COVERED_MB, "min_minor_frequency": MIN_MINOR_FREQUENCY,
}

# One code per position.
HOM, HET, MISSING = 0, 1, 2


def rare_markers(rows, data: Path) -> set[str]:
    """rsids on the file known to be rare: by gnomAD frequency, or in ClinVar with no known frequency."""
    paths = {n: data / f"{n}.sqlite" for n in ("gnomad", "gwas_genome_af", "rsid_identity", "clinvar.GRCh37")}
    if not all(p.is_file() for p in paths.values()):
        return set()
    wanted = sorted({r[0] for r in rows if r[1] in AUTOSOMES and r[0].startswith("rs")})
    known: set[str] = set()
    common: set[str] = set()

    def note(rsid: str, frequency: float | None) -> None:
        if frequency is not None:
            known.add(rsid)
            if MIN_MINOR_FREQUENCY <= frequency <= 1 - MIN_MINOR_FREQUENCY:
                common.add(rsid)

    def ask(db, query: str):
        for start in range(0, len(wanted), 900):
            chunk = wanted[start:start + 900]
            yield from db.execute(query.format(",".join("?" * len(chunk))), chunk)

    def connect(name: str):
        return closing(sqlite3.connect(f"{paths[name].resolve().as_uri()}?mode=ro", uri=True))

    with connect("gnomad") as db:
        for rsid, frequency in ask(db, "SELECT rsid, af FROM gnomad_frequencies WHERE rsid IN ({})"):
            note(rsid, frequency)
    with connect("rsid_identity") as db, connect("gwas_genome_af") as genome:
        for rsid, *site in ask(db, "SELECT rsid, chrom, pos38, ref38, alt38 FROM rsid_identity WHERE rsid IN ({})"):
            found = genome.execute("SELECT af FROM gwas_genome_af WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?",
                                   site).fetchone()
            note(rsid, found[0] if found else None)
    with connect("clinvar.GRCh37") as db:
        known.update(r for r, in ask(db, "SELECT DISTINCT rsid FROM clinvar_variants WHERE rsid IN ({})"))
    return known - common


def _positions(rows, skip) -> dict[str, dict[int, int]]:
    """Autosomal calls by chromosome and position. I/D rows are ignored."""
    out: dict[str, dict[int, int]] = {c: {} for c in AUTOSOMES}
    seen: dict[tuple[str, int], tuple[str, str]] = {}
    for rsid, chrom, pos, a1, a2 in rows:
        calls = out.get(chrom)
        if calls is None or rsid in skip or a1 in ("I", "D") or a2 in ("I", "D"):
            continue
        if a1 == "0" or a2 == "0":
            calls.setdefault(pos, MISSING)
            continue
        pair = (a1, a2) if a1 <= a2 else (a2, a1)
        # A read call beats an unread one. Two different reads count as unread
        # (our choice).
        first = seen.setdefault((chrom, pos), pair)
        calls[pos] = MISSING if first != pair else HOM if a1 == a2 else HET
    return out


def _eligible(codes: list[int]) -> list[bool]:
    """PLINK's test: enough of the windows over a marker look homozygous."""
    n = len(codes)
    size = min(WINDOW_SNPS, n)
    het = [0, *accumulate(c == HET for c in codes)]
    miss = [0, *accumulate(c == MISSING for c in codes)]
    hits = [0, *accumulate(
        het[i + size] - het[i] <= WINDOW_HET and miss[i + size] - miss[i] <= WINDOW_MISSING
        for i in range(n - size + 1))]
    last = n - size
    out = []
    for j in range(n):
        lo, hi = max(0, j - size + 1), min(j, last) + 1
        out.append(hits[hi] - hits[lo] >= WINDOW_THRESHOLD * (hi - lo))
    return out


def _segments(positions: list[int], codes: list[int]):
    """Runs within one gap-free block, as (start, end, homozygous markers)."""
    eligible = _eligible(codes)
    homs = [i for i, c in enumerate(codes) if c == HOM]
    i, n = 0, len(codes)
    while i < n:
        if not eligible[i]:
            i += 1
            continue
        j = i
        while j < n and eligible[j]:
            j += 1
        # Our choice: a run starts and ends on a homozygous call.
        a, b = bisect_right(homs, i - 1), bisect_right(homs, j - 1)
        i = j
        if b - a < MIN_SNPS:
            continue
        start, end = positions[homs[a]], positions[homs[b - 1]]
        length = end - start + 1
        if length >= MIN_KB * 1000 and length / (b - a) <= MAX_KB_PER_SNP * 1000:
            yield start, end, b - a


def analyze(rows, skip=frozenset()) -> dict:
    """Find runs of homozygosity on chromosomes 1-22. Rows are Scan.rows; skip is rare_markers()."""
    markers = 0
    covered = 0
    all_read = len({(chrom, pos) for _, chrom, pos, a1, a2 in rows
                    if chrom in AUTOSOMES and a1 in "ACGT" and a2 in "ACGT"})
    chromosomes = 0
    segments = []
    for chrom, calls in _positions(rows, skip).items():
        positions = sorted(calls)
        codes = [calls[p] for p in positions]
        # Unread positions do not count toward markers or coverage.
        read = [p for p, c in zip(positions, codes) if c != MISSING]
        markers += len(read)
        chromosomes += bool(read)
        covered += sum(b - a for a, b in zip(read, read[1:]) if b - a <= MAX_GAP_KB * 1000)
        # Split wherever read markers are too far apart, so no run or window
        # crosses a hole or a long unread stretch.
        cuts = [bisect_right(positions, a) - 1 for a, b in zip(read, read[1:])
                if b - a > MAX_GAP_KB * 1000]
        begin = 0
        for cut in [*cuts, len(positions) - 1]:
            for start, end, count in _segments(positions[begin:cut + 1], codes[begin:cut + 1]):
                segments.append({"chromosome": chrom, "start": start, "end": end,
                                 "mb": (end - start + 1) / 1e6, "markers": count})
            begin = cut + 1

    reason = ""
    if all_read < MIN_MARKERS:
        reason = (f"Only {all_read:,} positions on chromosomes 1 to 22 were read. At least "
                  f"{MIN_MARKERS:,} are needed, so long stretches could not be looked for.")
    elif markers < MIN_USEFUL_MARKERS:
        reason = (f"Only {markers:,} positions with common letters were read on chromosomes 1 to 22. "
                  f"At least {MIN_USEFUL_MARKERS:,} are needed, so long stretches could not be looked for.")
    elif chromosomes < len(AUTOSOMES) or covered < MIN_COVERED_MB * 1e6:
        reason = ("The read positions are too unevenly spread across chromosomes 1 to 22, "
                  "so long stretches could not be looked for.")
    out = {"status": "unknown" if reason else "ready", "reason": reason, "markers_used": markers,
           "rare_markers_skipped": len(skip),
           "settings": dict(SETTINGS), "count": None, "total_mb": None, "longest_mb": None,
           "percent_of_autosomes": None, "percent_from_1_5_mb": None, "by_length": [], "segments": [], "meaning": MEANING,
           "context": [dict(c) for c in CONTEXT], "sources": [dict(s) for s in SOURCES]}
    if reason:
        return out

    lengths = [s["mb"] for s in segments]
    for label, low, high in CLASSES:
        inside = [mb for mb in lengths if low <= mb < high]
        out["by_length"].append({"label": label, "count": len(inside),
                                 "total_mb": round(sum(inside), 2)})
    out.update(
        count=len(segments),
        total_mb=round(sum(lengths), 2),
        longest_mb=round(max(lengths, default=0), 2),
        # McQuillan 2008: the share of the autosome length covered by markers,
        # leaving out centromeres (here, every gap over the limit).
        percent_of_autosomes=round(100 * sum(lengths) / (covered / 1e6), 2),
        # The cutoff McQuillan 2008 used, so its figures in CONTEXT can be compared.
        percent_from_1_5_mb=round(100 * sum(mb for mb in lengths if mb >= 1.5) / (covered / 1e6), 2),
        segments=[{**s, "mb": round(s["mb"], 2)} for s in segments],
    )
    return out
