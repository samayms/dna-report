import json
import random
import sqlite3

import pytest

from dna_report import studies
from dna_report.cli import DATA

SITES = {  # rsid: (chrom, pos, ref, alt)
    "rs1": ("1", 100, "A", "G"), "rs2": ("1", 200, "C", "T"), "rs3": ("2", 300, "A", "T"),
    "rs4": ("2", 400, "A", "C"), "rs5": ("X", 500, "G", "A"),
}


def chip(**calls):
    return [(r, *SITES[r][:2], g[0], g[1]) for r, g in calls.items()]


def assoc(rsid="rs1", allele="G", trait="Height", p=1e-20, beta=1.2, ci="[1.10-1.30]",
          pubmed="1", uri=None, mlog=None):
    return (rsid, allele, trait, p, mlog, beta, ci, "GENE", pubmed, "other", uri)


def make(tmp_path, gwas=(), snpedia=(), votes=()):
    db = sqlite3.connect(tmp_path / "rsid_identity.sqlite")
    db.execute("CREATE TABLE rsid_identity (rsid, chrom, pos37, ref37, alt37, palindromic)")
    db.executemany("INSERT INTO rsid_identity VALUES (?,?,?,?,?,0)", [(r, *s) for r, s in SITES.items()])
    db.commit()
    db.close()
    db = sqlite3.connect(tmp_path / "gwas.sqlite")
    db.execute("CREATE TABLE gwas_associations (rsid, risk_allele, trait, p_value, pvalue_mlog, or_beta, "
               "ci_text, gene, pubmed_id, trait_category, mapped_trait_uri)")
    db.executemany("INSERT INTO gwas_associations VALUES (?,?,?,?,?,?,?,?,?,?,?)", gwas)
    db.execute("CREATE TABLE gwas_direction_votes (rsid, group_kind, group_value, risk_allele, odds_raising_count)")
    db.executemany("INSERT INTO gwas_direction_votes VALUES (?,?,?,?,?)", votes)
    db.commit()
    db.close()
    db = sqlite3.connect(tmp_path / "snpedia.sqlite")
    db.execute("CREATE TABLE snpedia_genotypes (rsid, allele1, allele2, magnitude, repute, summary, gene, orientation)")
    db.executemany("INSERT INTO snpedia_genotypes VALUES (?,?,?,?,?,?,?,?)", snpedia)
    db.commit()
    db.close()
    return tmp_path


def only(tmp_path, row, call="AG", rsid="rs1"):
    out = studies.analyze(chip(**{rsid: call}), make(tmp_path, [row]))
    return out["traits"][0]["variants"][0], out


@pytest.mark.parametrize("beta,ci,direction,odds", [
    (1.2, "[1.10-1.30]", "raises", 1.2),
    (0.8, "[0.70-0.90]", "lowers", 0.8),
    (0.3, "[0.2-0.4] unit increase", "raises", None),
    (0.3, "mmol/L decrease", "lowers", None),
    (0.3, None, "unclear", None),
    (-0.3, "NR", "unclear", None),
    (1.02, "[0.98-1.06]", "unclear", None),
    (float("inf"), "[1.1-1.3]", "unclear", None),
])
def test_direction(tmp_path, beta, ci, direction, odds):
    v, _ = only(tmp_path, assoc(beta=beta, ci=ci))
    assert (v["direction"], v["odds_ratio"], v["copies"]) == (direction, odds, 1)


def test_copies(tmp_path):
    data = make(tmp_path, [assoc()])
    for call, copies in (("AA", 0), ("AG", 1), ("GG", 2)):
        assert studies.analyze(chip(rs1=call), data)["traits"][0]["variants"][0]["copies"] == copies


def test_strand_flip(tmp_path):
    v, _ = only(tmp_path, assoc(allele="C"))  # site A/G, so C on the paper's strand is G
    assert (v["letter"], v["strand_flipped"], v["copies"]) == ("G", True, 1)


@pytest.mark.parametrize("row,call,rsid", [
    (assoc(rsid="rs3", allele="T"), "AT", "rs3"),  # palindromic
    (assoc(allele=None), "AG", "rs1"),
    (assoc(allele="?"), "AG", "rs1"),
])
def test_unclear_letter_claims_nothing(tmp_path, row, call, rsid):
    v, out = only(tmp_path, row, call, rsid)
    assert (v["direction"], v["copies"], v["odds_ratio"], v["effect_text"]) == ("unclear", None, None, None)
    assert out["counts"]["unclear"] == 1


def test_unclear_counts_only_variants_with_no_readable_study(tmp_path):
    data = make(tmp_path, [assoc(), assoc(trait="Weight", allele=None)])
    assert studies.analyze(chip(rs1="AG"), data)["counts"]["unclear"] == 0


def test_x_copies_are_not_given(tmp_path):
    v, _ = only(tmp_path, assoc(rsid="rs5", allele="A"), "AA", "rs5")
    assert v["copies"] is None


@pytest.mark.parametrize("row", [
    ("rs1", "1", 100, "0", "0"), ("rs1", "1", 100, "I", "D"), ("rs1", "1", 101, "A", "G"),
    ("rs1", "2", 100, "A", "G"), ("rs1", "1", 100, "A", "T"), ("rs9", "1", 100, "A", "G"),
])
def test_rows_that_are_not_used(tmp_path, row):
    out = studies.analyze([row], make(tmp_path, [assoc()]))
    assert out["traits"] == [] and out["counts"]["matched"] == 0


def test_p_limit_and_underflow(tmp_path):
    data = make(tmp_path, [assoc(trait="weak", p=1e-6), assoc(trait="tiny", p=None, mlog=400.0)])
    out = studies.analyze(chip(rs1="AG"), data)
    assert [t["trait"] for t in out["traits"]] == ["tiny"]


def test_disagreeing_studies(tmp_path):
    rows = [assoc(), assoc(beta=0.8, ci="[0.70-0.90]", p=1e-9, pubmed="2")]
    v, _ = only(tmp_path, rows[0])
    assert v["direction"] == "raises"
    (tmp_path / "two").mkdir()
    out = studies.analyze(chip(rs1="AG"), make(tmp_path / "two", rows))
    assert out["traits"][0]["variants"][0]["direction"] == "unclear"
    assert out["traits"][0]["studies"] == 2


def test_other_letter_vote_cancels_direction(tmp_path):
    data = make(tmp_path, [assoc()], votes=[("rs1", "trait", "Height", "A", 1)])
    assert studies.analyze(chip(rs1="AG"), data)["traits"][0]["variants"][0]["direction"] == "unclear"


@pytest.mark.parametrize("trait", [
    "Intelligence", "Educational attainment", "Household income (MTAG)", "Age at first sexual intercourse",
    "Neuroticism", "Crystallized knowledge", "Picture vocabulary test score", "Risk taking (standard GWA)", "Antisocial behaviour", "Cognitive performance",
])
def test_blocked_topics(tmp_path, trait):
    out = studies.analyze(chip(rs1="AG"), make(tmp_path, [assoc(trait=trait)]))
    assert out["traits"] == [] and out["counts"]["left_out"] == 1


@pytest.mark.parametrize("trait", [
    "Sex hormone-binding globulin levels", "Prostate cancer (aggressive)", "Waist-hip ratio (sexual dimorphism)",
])
def test_not_blocked(tmp_path, trait):
    assert studies.analyze(chip(rs1="AG"), make(tmp_path, [assoc(trait=trait)]))["counts"]["left_out"] == 0


def note(x, y, orientation="plus", magnitude=3, summary="note", rsid="rs1"):
    return (rsid, x, y, magnitude, "Good", summary, "GENE", orientation)


def test_snpedia(tmp_path):
    data = make(tmp_path, snpedia=[
        note("T", "C", "minus", summary="minus strand"),
        note("C", "T", summary="other genotype", rsid="rs2"),
        note("C", "C", magnitude=1, summary="dull", rsid="rs2"),
        note("A", "A", "", summary="no strand", rsid="rs4"),
        note("G", "G", summary="Warrior gene", rsid="rs5"),
    ])
    out = studies.analyze(chip(rs1="AG", rs2="CC", rs4="AA", rs5="GG"), data)
    assert [n["summary"] for n in out["notes"]] == ["minus strand"]
    assert out["notes"][0]["community_written"] and out["counts"]["left_out"] == 1


def test_caps(tmp_path, monkeypatch):
    rows = [assoc(trait=f"trait {i}") for i in range(50)]
    data = make(tmp_path, rows, [note("A", "G")])
    monkeypatch.setattr(studies, "MAX_JSON", 4000)
    monkeypatch.setattr(studies, "MAX_NOTES", 0)
    out = studies.analyze(chip(rs1="AG"), data)
    assert 0 < len(out["traits"]) < 50 and out["counts"]["traits_total"] == 50
    assert out["notes"] == [] and out["counts"]["notes_total"] == 1
    assert len(json.dumps(out["traits"])) < 4000 and "were cut" in out["reason"]


def test_top_five(tmp_path, monkeypatch):
    monkeypatch.setattr(studies, "TOP_VARIANTS", 2)
    rows = [assoc(p=1e-9), assoc(rsid="rs2", allele="T", p=1e-30), assoc(rsid="rs4", allele="C", p=1e-10)]
    trait = studies.analyze(chip(rs1="AG", rs2="CT", rs4="AC"), make(tmp_path, rows))["traits"][0]
    assert trait["variants_total"] == 3 and [v["rsid"] for v in trait["variants"]] == ["rs2", "rs4"]


def test_missing_database(tmp_path):
    out = studies.analyze([], tmp_path)
    assert out["status"] == "unknown" and "gwas.sqlite" in out["reason"]


@pytest.mark.databases
def test_real_tables():
    """Fake genotypes at real public positions."""
    identity = studies._open(DATA / "rsid_identity.sqlite")
    gwas = studies._open(DATA / "gwas.sqlite")
    pick = random.Random(1)
    rsids = [r[0] for r in gwas.execute(
        "SELECT DISTINCT rsid FROM gwas_associations WHERE p_value <= 5e-8 LIMIT 3000")]
    rows = []
    for rsid in pick.sample(rsids, 500):
        found = identity.execute("SELECT chrom, pos37, ref37, alt37 FROM rsid_identity WHERE rsid = ? "
                                 "AND length(ref37) = 1 AND length(alt37) = 1", (rsid,)).fetchone()
        if found:
            rows.append((rsid, found[0], found[1], found[2], found[3]))
    identity.close()
    gwas.close()
    out = studies.analyze(rows, DATA)
    assert out["status"] == "ready" and out["traits"] and out["counts"]["matched"] > 100
    assert len(json.dumps(out, allow_nan=False)) < 3_100_000
    assert not any(studies.BLOCKED.search(t["trait"]) for t in out["traits"])


def test_rare_spare_letters_do_not_make_a_match_unclear(tmp_path):
    import sqlite3
    data = make(tmp_path, gwas=[assoc()])
    db = sqlite3.connect(data / "rsid_identity.sqlite")
    db.execute("DROP TABLE rsid_identity")
    db.execute("CREATE TABLE rsid_identity (rsid, chrom, pos37, ref37, alt37, pos38, ref38, alt38, palindromic)")
    rows = chip(rs1="AG")
    _, chrom, pos, _, _ = rows[0]
    db.executemany("INSERT INTO rsid_identity VALUES ('rs1', ?, ?, 'A', ?, 9, 'A', ?, 0)",
                   [(chrom, pos, "G", "G"), (chrom, pos, "C", "C")])
    db.commit()
    db.close()
    assert studies.analyze(rows, data)["traits"][0]["variants"][0]["direction"] == "unclear"
    db = sqlite3.connect(data / "gwas_genome_af.sqlite")
    db.execute("CREATE TABLE gwas_genome_af (chrom, pos, ref, alt, af, af_grpmax, max_group_af)")
    db.executemany("INSERT INTO gwas_genome_af VALUES (?, 9, 'A', ?, ?, NULL, ?)",
                   [(chrom, "G", 0.3, 0.4), (chrom, "C", 0.0, 0.0001)])
    db.commit()
    db.close()
    [v] = studies.analyze(rows, data)["traits"][0]["variants"]
    assert (v["letter"], v["copies"], v["direction"]) == ("G", 1, "raises")


def test_known_ancestry_chip_errors(tmp_path):
    data = make(tmp_path, snpedia=[note("A", "G", summary="Likely miscall in Ancestry data; otherwise, x", magnitude=0)])
    assert list(studies.known_miscalls(chip(rs1="AG"), data)) == ["rs1"]
    assert studies.known_miscalls(chip(rs1="AA"), data) == {}
    assert studies.known_miscalls(chip(rs1="AG"), tmp_path / "none") == {}
