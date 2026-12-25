"""Run the real allelix pipeline once on the fake file. Needs the downloaded databases."""

import json

import pytest

from dna_report import cli, fake

pytestmark = pytest.mark.databases


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    missing = [n for n in cli.NEEDED if not (cli.DATA / n).exists()]
    if missing or not cli.CLINGEN.exists():
        pytest.skip(f"Databases are missing: {', '.join(missing) or 'clingen.csv'}")
    tmp = tmp_path_factory.mktemp("report")
    cli.make_report(fake.write(tmp / "fake_ancestry.txt"), tmp)
    return json.loads((tmp / "report.json").read_text("utf-8"))


def clinvar(report, rsid):
    return [f for f in report["findings"] if f["rsid"] == rsid and f["source"] == "ClinVar"]


@pytest.mark.parametrize("rsid,gene,label", [
    ("rs1800562", "HFE", "possible_carrier"),
    ("rs28929474", "SERPINA1", "possible_at_risk"),
    ("rs34637584", "LRRK2", "possible_at_risk"),
    ("rs334", "HBB", "possible_carrier"),
    ("rs36053993", "MUTYH", "possible_carrier"),
    ("rs6025", "F5", "possible_at_risk"),
    ("rs1050828", "G6PD", "unclear"),
])
def test_labels_of_known_variants(built, rsid, gene, label):
    found = clinvar(built, rsid)
    assert [(f["gene"], f["label"]) for f in found] == [(gene, label)]


def test_copies_and_stars(built):
    hfe, = clinvar(built, "rs1800562")
    assert (hfe["copies"], hfe["stars"]) == (1, 2)
    serpina1, = clinvar(built, "rs28929474")
    assert serpina1["copies"] == 2


@pytest.mark.parametrize("rsid", ["rs113993960", "rs80357906", "rs387906309"])
def test_indel_codes_give_no_finding(built, rsid):
    assert [f for f in built["findings"] if f["rsid"] == rsid] == []


@pytest.mark.parametrize("rsid", ["rs5742904", "rs3918290"])
def test_normal_results_give_no_clinvar_finding(built, rsid):
    assert clinvar(built, rsid) == []


@pytest.mark.parametrize("rsid,status", [
    ("rs5742904", "normal"),
    ("rs3918290", "normal"),
    ("rs1799963", "not_read"),
    ("rs7412", "not_on_chip"),
    ("rs113993960", "cant_interpret"),
    ("rs80357906", "cant_interpret"),
    ("rs387906309", "cant_interpret"),
    ("rs6025", "found"),
])
def test_checked_variant_status(built, rsid, status):
    assert [v["status"] for v in built["checked_variants"] if v["rsid"] == rsid] == [status]


@pytest.mark.parametrize("rsid", ["rs113993960", "rs80357906"])
def test_indel_codes_are_listed_as_not_checked(built, rsid):
    assert rsid in [n["rsid"] for n in built["not_checked"]]


def test_report_is_marked_synthetic(built):
    assert built["is_synthetic"] is True


def test_rare_or_unknown_frequency_is_never_reliable(built):
    assert built["findings"]
    for f in built["findings"]:
        frequency = f["population_frequency"]
        if frequency is None:
            assert f["reliability"] == "unknown", f["id"]
        elif frequency < 0.01:
            assert f["reliability"] == "low", f["id"]


def test_factor_v_leiden_uses_the_risk_letters_frequency(built):
    [f] = clinvar(built, "rs6025")
    assert 0.01 < f["population_frequency"] < 0.05
    assert "drug response" in f["significance"] and "Pathogenic" in f["significance"]


def test_one_drug_finding_per_variant(built):
    rsids = [f["rsid"] for f in built["findings"] if f["source"] == "ClinPGx"]
    assert rsids and len(rsids) == len(set(rsids))


def test_new_sections_are_present_and_unknowns_stay_unknown(built):
    got = {t["id"]: t["result"] for t in built["traits"]}
    assert len(got) == 8 and got["eye_color"] == "Blue eyes unlikely" and got["red_hair"] == "Unknown"
    # The small fake file has too few markers for either of these.
    assert built["identical_stretches"]["status"] == "unknown" and built["identical_stretches"]["count"] is None
    assert built["maternal_line"]["status"] == "unknown" and built["maternal_line"]["haplogroup"] is None
    assert "counts" in built["studies"]
