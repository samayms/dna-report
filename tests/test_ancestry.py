import zipfile

import pytest

from dna_report import ancestry, fake

CHECKED = {v["rsid"]: v for v in ancestry.load_checked()}


def status(tmp_path, rsid, *rows):
    scan = ancestry.scan(fake.write(tmp_path / "f.txt", [("rs1", "1", 1, "A", "A"), *rows]), set(CHECKED))
    return ancestry.check(CHECKED[rsid], scan.calls.get(rsid))["status"]


@pytest.mark.parametrize("a1,a2,want", [
    ("G", "G", "normal"), ("G", "A", "found"), ("A", "A", "found"),
    ("0", "0", "not_read"), ("G", "0", "not_read"),
    ("I", "D", "cant_interpret"), ("G", "T", "cant_interpret"),
])
def test_status_of_a_single_letter_variant(tmp_path, a1, a2, want):
    assert status(tmp_path, "rs1800562", ("rs1800562", "6", 26093141, a1, a2)) == want


@pytest.mark.parametrize("a1,a2,want", [("C", "C", "normal"), ("C", "T", "found"), ("T", "T", "found")])
def test_factor_v_leiden_where_the_reference_is_the_risk_letter(tmp_path, a1, a2, want):
    assert status(tmp_path, "rs6025", ("rs6025", "1", 169519049, a1, a2)) == want


@pytest.mark.parametrize("a1,a2", [("I", "I"), ("I", "D"), ("D", "D"), ("A", "A")])
def test_indels_are_never_normal(tmp_path, a1, a2):
    assert status(tmp_path, "rs113993960", ("rs113993960", "7", 117199645, a1, a2)) == "cant_interpret"


def test_missing_wrong_place_and_conflicting_rows(tmp_path):
    assert status(tmp_path, "rs1800562") == "not_on_chip"
    assert status(tmp_path, "rs1800562", ("rs1800562", "6", 26092913, "G", "G")) == "cant_interpret"
    assert status(tmp_path, "rs1800562", ("rs1800562", "6", 26093141, "G", "G"),
                  ("rs1800562", "6", 26093141, "G", "A")) == "cant_interpret"


def test_counts_marker_and_zip(tmp_path):
    path = fake.write(tmp_path / "f.txt")
    with zipfile.ZipFile(tmp_path / "f.zip", "w") as z:
        z.write(path, "AncestryDNA.txt")
    for p in (path, tmp_path / "f.zip"):
        s = ancestry.scan(p, set(CHECKED))
        assert (s.is_synthetic, s.total, s.not_read, s.indel_calls) == (True, len(fake.ROWS), 1, 3)


def test_errors_never_show_genotypes(tmp_path):
    p = tmp_path / "bad.txt"
    p.write_text(fake.HEADER + "rs1800562\t6\tSECRET\tG\tA\n")
    with pytest.raises(ancestry.BadFile) as e:
        ancestry.scan(p, set())
    assert "SECRET" not in str(e.value) and "rs1800562" not in str(e.value)


def test_other_companies_files_are_refused(tmp_path):
    p = tmp_path / "x.txt"
    p.write_text("# 23andMe\nrs1\t1\t1\tAA\n")
    with pytest.raises(ancestry.BadFile):
        ancestry.scan(p, set())


def test_every_row_is_kept_with_plain_chromosome_names(tmp_path):
    rows = [("rs1", "1", 5, "A", "G"), ("rs2", "26", 263, "G", "G"), ("rs3", "24", 9, "0", "0")]
    s = ancestry.scan(fake.write(tmp_path / "f.txt", rows), set())
    assert s.rows == [("rs1", "1", 5, "A", "G"), ("rs2", "MT", 263, "G", "G"), ("rs3", "Y", 9, "0", "0")]
    assert "rs1" not in repr(s)
