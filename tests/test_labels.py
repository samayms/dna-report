import pytest

from dna_report import labels


def label(zyg, codes, chrom="6", acmg=False, other=False):
    return labels.disease_label(zyg, chrom, codes, in_acmg=acmg, other_variant_in_gene=other)[0]


@pytest.mark.parametrize("zyg,codes,extra,want", [
    ("heterozygous", ["AR"], {}, "possible_carrier"),
    ("homozygous", ["AR"], {}, "possible_at_risk"),
    ("heterozygous", ["AD"], {}, "possible_at_risk"),
    ("heterozygous", ["SD"], {}, "possible_at_risk"),
    ("heterozygous", ["AD", "AR"], {}, "unclear"),
    ("heterozygous", ["AD", "AR"], {"acmg": True}, "possible_at_risk"),
    ("heterozygous", ["AR"], {"other": True}, "unclear"),
    ("heterozygous", [], {}, "unclear"),
    ("heterozygous", ["XL"], {"chrom": "X"}, "unclear"),
    ("heterozygous", ["XL"], {"chrom": "X", "acmg": True}, "possible_at_risk"),
    ("heterozygous", ["AD"], {"chrom": "X"}, "possible_at_risk"),
    ("heterozygous", ["AR"], {"chrom": "X"}, "possible_carrier"),
    ("homozygous", ["XL"], {"chrom": "X"}, "possible_at_risk"),
    ("half_call", ["AD"], {}, "unclear"),
])
def test_labels(zyg, codes, extra, want):
    assert label(zyg, codes, **extra) == want


def test_stars_follow_clinvar_and_never_guess():
    assert labels.stars("practice guideline") == 4
    assert labels.stars("criteria_provided,_multiple_submitters,_no_conflicts") == 2
    assert labels.stars("no assertion criteria provided") == 0
    assert labels.stars("something new") is None
    assert labels.stars(None) is None


@pytest.mark.parametrize("af,want", [(None, "unknown"), (0.0, "low"), (0.0099, "low"), (0.01, "higher")])
def test_rare_or_unknown_is_never_reliable(af, want):
    assert labels.reliability(af)[0] == want


@pytest.mark.parametrize("text,want", [
    ("Pathogenic", True), ("Pathogenic/Likely pathogenic", True), ("Likely pathogenic", True),
    ("Pathogenic/Pathogenic, low penetrance|risk factor", True),
    ("Conflicting classifications of pathogenicity", False), ("Uncertain significance", False),
    ("Benign", False), ("Likely benign", False), ("drug response", False), ("", False),
])
def test_pathogenic(text, want):
    assert labels.is_pathogenic(text) is want


def test_clingen_uses_the_matching_condition_and_drops_weak_links(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text('"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION"\n'
                 '"G","1","disease one","M","AD","S","Definitive"\n'
                 '"G","1","disease two","M","AR","S","Strong"\n'
                 '"W","1","weak","M","AD","S","Disputed"\n')
    c = labels.load_clingen(p)
    assert labels.inheritance_for("G", "Disease one; not provided", c) == ["AD"]
    assert labels.inheritance_for("G", "Disease one|other", c) == ["AD", "AR"]
    assert labels.inheritance_for("G", "other", c) == ["AD", "AR"]
    assert labels.inheritance_for("W", "weak", c) == []
