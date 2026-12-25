import sqlite3

import pytest

from dna_report import cli, traits


def result(trait, **letters):
    calls = {r: {(*traits.MARKERS[r][:2], g[0], g[1])} for r, g in letters.items()}
    return next(t for t in traits.analyze(calls) if t["id"] == trait)


@pytest.mark.parametrize("trait,letters,words,percent,overall", [
    ("eye_color", {"rs12913832": "GG"}, "Blue eyes more likely", 72, 46),
    ("eye_color", {"rs12913832": "GA"}, "Blue eyes unlikely", 7, 46),
    ("eye_color", {"rs12913832": "AA"}, "Blue eyes very unlikely", 1, 46),
    ("alcohol_flush", {"rs671": "GG"}, "Flushing from this gene unlikely", 18, 52),
    ("alcohol_flush", {"rs671": "GA"}, "Flushing likely", 84, 52),
    ("alcohol_flush", {"rs671": "AA"}, "Flushing very likely", 93, 52),
    ("asparagus_smell", {"rs4481887": "GG"}, "Slightly less likely to smell it", 57, 63),
    ("asparagus_smell", {"rs4481887": "AA"}, "Slightly more likely to smell it", 74, 63),
    ("light_sneeze", {"rs10427255": "CC"}, "Slightly more likely", 40, 32),
    ("light_sneeze", {"rs10427255": "TC"}, "About average", 32, 32),
    ("light_sneeze", {"rs10427255": "TT"}, "Slightly less likely", 28, 32),
    ("bitter_taste", {"rs713598": "CC", "rs1726866": "AA", "rs10246939": "TT"}, "Probably can't taste it", 19, 59),
    ("bitter_taste", {"rs713598": "CG", "rs1726866": "AG", "rs10246939": "TC"}, "Probably can taste it", 84, 59),
    ("bitter_taste", {"rs713598": "GG", "rs1726866": "GG", "rs10246939": "CC"}, "Probably can taste it", 89, 59),
    ("earwax", {"rs17822931": "TT"}, "Very likely dry", None, None),
    ("earwax", {"rs17822931": "CT"}, "Very likely wet", None, None),
    ("lactose", {"rs4988235": "GA"}, "Likely keeps digesting it", None, None),
    ("lactose", {"rs4988235": "GG"}, "May digest it less well with age", None, None),
])
def test_results(trait, letters, words, percent, overall):
    t = result(trait, **letters)
    assert (t["status"], t["result"], t["percent"], t["overall_percent"]) == ("ready", words, percent, overall)


RED = {"rs1805006": "CC", "rs1805007": "CC", "rs1805008": "CC", "rs1805009": "GG"}


@pytest.mark.parametrize("change,words,percent", [
    ({}, "Red hair unlikely", None),
    ({"rs1805007": "CT"}, "Red hair unlikely, but you may carry it", None),
    ({"rs1805007": "TT"}, "Red hair more likely", 67),
    ({"rs1805007": "CT", "rs1805009": "GC"}, "Red hair more likely", 67),
    ({"rs1805008": "00"}, "Unknown", None),
    ({"rs1805008": "00", "rs1805007": "TT"}, "Red hair more likely", 67),
])
def test_red_hair(change, words, percent):
    t = result("red_hair", **{**RED, **change})
    assert (t["result"], t["percent"]) == (words, percent)


@pytest.mark.parametrize("letters,status", [("00", "not_read"), ("ID", "cant_interpret"), ("CC", "cant_interpret")])
def test_unreadable_calls_give_no_result(letters, status):
    t = result("eye_color", rs12913832=letters)
    assert (t["status"], t["result"], t["percent"], t["overall_percent"]) == ("unknown", "Unknown", None, None)
    assert t["markers"][0]["status"] == status


def test_empty_wrong_place_and_conflicting_calls_are_unknown():
    for calls in ({}, {"rs671": {("12", 1, "G", "G")}},
                  {"rs671": {("12", 112241766, "G", "G"), ("12", 112241766, "G", "A")}}):
        assert {t["result"] for t in traits.analyze(calls)} == {"Unknown"}


def test_mixed_or_partly_read_taste_markers_give_no_result():
    assert result("bitter_taste", rs713598="CC", rs1726866="GG", rs10246939="CC")["status"] == "unknown"
    assert result("bitter_taste", rs713598="CC", rs1726866="AA")["status"] == "unknown"


def test_counts_add_up_and_every_trait_is_sourced():
    for base in traits.SINGLE:
        rows = base["genotypes"].values()
        assert (sum(r[1] for r in rows), sum(r[2] for r in rows)) == base["all"], base["id"]
    for t in traits.analyze({}):
        assert t["sources"] and t["group"] and t["caution"]


@pytest.mark.databases
def test_positions_and_letters_match_the_public_table():
    path = cli.DATA / "rsid_identity.sqlite"
    if not path.exists():
        pytest.skip("Database is missing.")
    db = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    for rsid, (chrom, pos, letters) in traits.MARKERS.items():
        rows = db.execute("SELECT chrom, pos37, ref37, alt37 FROM rsid_identity WHERE rsid = ?", (rsid,)).fetchall()
        assert {(c, p) for c, p, _, _ in rows} == {(chrom, pos)}, rsid
        assert {frozenset((r, a)) for _, _, r, a in rows} >= {frozenset(letters)}, rsid
    db.close()
