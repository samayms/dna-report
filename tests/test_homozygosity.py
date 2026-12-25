"""Generated chip-like data only."""

from __future__ import annotations

import random
import time

import pytest

from dna_report import fake, homozygosity
from dna_report.homozygosity import analyze

# GRCh37 autosome lengths in Mb, rounded, and a made-up 3 Mb hole in each.
LENGTHS = [249, 243, 198, 191, 181, 171, 159, 146, 141, 136, 135,
           134, 115, 107, 103, 90, 81, 78, 59, 63, 48, 51]
SPACING = 4400   # about 650,000 rows
HET_RATE = 0.3


def hole(chrom: int) -> tuple[int, int]:
    middle = LENGTHS[chrom - 1] * 400_000
    return middle, middle + 3_000_000


@pytest.fixture(scope="module")
def base():
    rng = random.Random(1)
    rows = []
    for chrom, mb in enumerate(LENGTHS, start=1):
        low, high = hole(chrom)
        for pos in range(10_000, mb * 1_000_000, SPACING):
            pos += rng.randrange(SPACING // 2)
            if low <= pos < high:
                continue
            a2 = "G" if rng.random() < HET_RATE else "A"
            rows.append((f"rs{len(rows)}", str(chrom), pos, "A", a2))
    return rows


def plant(rows, *spans, call=("A", "A")):
    return [(r[0], r[1], r[2], *call)
            if any(r[1] == c and s <= r[2] <= e for c, s, e in spans) else r for r in rows]


def assert_runs(result, *spans):
    assert result["status"] == "ready"
    found = result["segments"]
    assert [s["chromosome"] for s in found] == [c for c, _, _ in spans]
    for seg, (_, start, end) in zip(found, spans):
        assert abs(seg["start"] - start) < 200_000
        assert abs(seg["end"] - end) < 200_000


def test_random_data_has_no_runs(base):
    started = time.perf_counter()
    result = analyze(base)
    assert time.perf_counter() - started < 10
    assert len(base) > 600_000
    assert (result["status"], result["count"], result["total_mb"]) == ("ready", 0, 0)


def test_planted_runs_and_ignored_chromosomes(base):
    spans = [("2", 20_000_000, 22_500_000), ("5", 100_000_000, 112_000_000)]
    extra = [(f"x{i}", c, 1_000_000 + i * 4000, "A", "A")
             for c in ("X", "Y", "MT") for i in range(3000)]
    rows = plant(base, *spans) + extra + base[:100]  # duplicate positions
    random.Random(2).shuffle(rows)
    result = analyze(rows)
    assert_runs(result, *spans)
    assert result["count"] == 2
    assert result["longest_mb"] == pytest.approx(12, abs=0.3)
    assert result["total_mb"] == pytest.approx(14.5, abs=0.5)
    assert 0.4 < result["percent_of_autosomes"] < 0.7
    assert [c["count"] for c in result["by_length"]] == [1, 0, 1]


def test_one_wrong_het_does_not_split(base):
    span = ("3", 30_000_000, 40_000_000)
    rows = plant(base, span)
    rows = plant(rows, ("3", 35_000_000, 35_005_000), call=("A", "G"))
    assert_runs(analyze(rows), span)


def test_unread_and_gaps_are_not_identical(base):
    low, high = hole(4)
    rows = plant(base, ("4", low - 4_000_000, high + 4_000_000), ("6", 20_000_000, 40_000_000))
    rows = plant(rows, ("6", 27_000_000, 33_000_000), call=("0", "0"))
    assert_runs(analyze(rows), ("4", low - 4_000_000, low), ("4", high, high + 4_000_000),
                ("6", 20_000_000, 27_000_000), ("6", 33_000_000, 40_000_000))


def test_runs_on_two_chromosomes_stay_apart(base):
    spans = [("7", 154_000_000, 159_000_000), ("8", 10_000, 5_000_000)]
    assert_runs(analyze(plant(base, *spans)), *spans)


@pytest.mark.parametrize("rows", [
    [(r[0], r[1], r[2], r[3], r[4]) for r in fake.ROWS],
    [],
])
def test_small_file_is_unknown(rows):
    result = analyze(rows)
    assert result["status"] == "unknown" and result["reason"]
    assert result["count"] is None and result["total_mb"] is None


def test_uneven_markers_are_unknown():
    rows = [(f"rs{i}", "1", 10_000 + i * 700, "A", "A") for i in range(320_000)]
    result = analyze(rows)
    assert result["status"] == "unknown" and "unevenly" in result["reason"]


def test_short_runs_are_left_out_of_the_comparison_figure(base):
    result = analyze(plant(base, ("9", 80_000_000, 81_250_000), ("10", 60_000_000, 66_000_000)))
    assert result["count"] == 2
    assert 0 < result["percent_from_1_5_mb"] < result["percent_of_autosomes"]


def test_packed_rare_markers_do_not_look_like_a_run(base):
    # A gene full of rare disease markers, where nearly everyone has two matching letters.
    rare = [(f"rare{i}", "11", 100_000_000 + i * 150, "C", "C") for i in range(10_000)]
    assert analyze(base + rare)["count"] == 1
    assert analyze(base + rare, {r[0] for r in rare})["count"] == 0


def test_minimum_counts_all_markers_but_enough_must_be_useful(base):
    ids = [r[0] for r in base]
    third = analyze(plant(base, ("2", 50_000_000, 68_000_000)), {x for i, x in enumerate(ids) if i % 3})
    assert_runs(third, ("2", 50_000_000, 68_000_000))
    assert third["markers_used"] < homozygosity.MIN_MARKERS
    tenth = analyze(base, {x for i, x in enumerate(ids) if i % 10})
    assert tenth["status"] == "unknown" and "common letters" in tenth["reason"]
    assert tenth["count"] is None


@pytest.mark.databases
def test_known_rare_markers_are_recognised():
    from dna_report import cli
    if any(not (cli.DATA / n).exists() for n in cli.NEEDED):
        pytest.skip("Databases are missing.")
    rows = [("rs334", "11", 5248232, "T", "T"), ("rs34637584", "12", 40734202, "G", "G"),
            ("rs1801133", "1", 11856378, "G", "A"), ("rs4988235", "2", 136608646, "A", "G")]
    assert homozygosity.rare_markers(rows, cli.DATA) == {"rs334", "rs34637584"}
