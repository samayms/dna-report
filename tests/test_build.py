"""Rules in report.build, using small made-up allelix reports."""

import copy
import types

import pytest

from dna_report import ancestry, cli, report

ROW = {
    "source": "clinvar", "rsid": "rs9", "significance": "clinvar_pathogenic", "category": "clinical",
    "magnitude": 9.0, "description": "", "genotype_match": "AG", "condition": "disease one", "gene": "G",
    "review_status": "criteria provided, single submitter", "alt": "G", "allele_frequency": None, "trait": "",
    "clinvar_aggregate": "Pathogenic", "aggregate_review_status": "reviewed by expert panel",
    "clinvar_allele_af": None, "chromosome": "1", "position": 5, "ref": "A", "zygosity": "heterozygous",
}
BASE = {
    "schema_version": "19", "input": {"total_variants": 1, "build": "GRCh37"},
    "sources": [{"name": "clinvar", "display_name": "ClinVar", "state": "used", "version": "v"}],
    "annotations": [], "report_warnings": [], "high_value_unchecked": [], "high_value_no_calls": [],
    "clinvar": {"pathogenic_rows_scored_down": 0, "unrecognised_rows_hidden": 0,
                "common_allele_rows_scored_down": 0, "scored_down_variants": []},
}
CLINGEN = {"G": [("disease one", "AR")]}


def build(rows=(), **changes):
    data = {**copy.deepcopy(BASE), "annotations": [{**ROW, **r} for r in rows], **changes}
    return report.build(data, ancestry.Scan(total=1), [], CLINGEN, "d", frozenset())


def test_clinvar_must_have_been_used():
    skipped = [{"name": "clinvar", "display_name": "ClinVar", "state": "skipped", "version": None}]
    with pytest.raises(report.BadAllelixReport):
        build(sources=skipped)


def test_things_allelix_could_not_check_are_kept():
    out = build(
        report_warnings=[{"code": "di_calls_not_checked", "message": "Some calls", "count": 3}],
        high_value_unchecked=[{"rsid": "rs8", "gene": "Q", "name": "x", "reason": "di_call", "call": "DI",
                               "message": "not checked", "chromosome": "1", "position": 1}],
        high_value_no_calls=[{"rsid": "rs7", "gene": "R", "note": "n", "reason": "no_call"}],
        clinvar={**BASE["clinvar"], "pathogenic_rows_scored_down": 2})
    assert {n["rsid"] for n in out["not_checked"]} == {"rs8", "rs7"}
    assert out["notices"][0]["count"] == 3
    assert any(n["code"] == "clinvar_scored_down" and n["count"] == 2 for n in out["notices"])


def test_submission_wording_is_used_when_clinvar_has_no_overall_one():
    assert build([{"clinvar_aggregate": ""}])["findings"][0]["label"] == "possible_carrier"


def test_conflicting_entries_are_unclear():
    f = build([{"clinvar_aggregate": "Conflicting classifications of pathogenicity"}])["findings"][0]
    assert f["label"] == "unclear"


def test_two_variants_in_one_recessive_gene_are_unclear():
    out = build([{}, {"rsid": "rs10", "position": 6}])
    assert [f["label"] for f in out["findings"]] == ["unclear", "unclear"]


def test_allelix_errors_do_not_reach_the_screen(monkeypatch, tmp_path):
    failed = types.SimpleNamespace(returncode=1, stdout="", stderr="rs1 6 5 G A")
    monkeypatch.setattr(cli.subprocess, "run", lambda *a, **k: failed)
    with pytest.raises(cli.Stop) as e:
        cli.run_allelix(tmp_path / "x", tmp_path / "y")
    assert "rs1" not in str(e.value)


def test_drug_rows_for_one_variant_become_one_finding():
    drug = {"source": "pharmgkb", "clinvar_aggregate": "", "significance": "pharmgkb_loe_1a", "condition": ""}
    out = build([{**drug, "description": "ClinPGx: drugone \u2014 text one"},
                 {**drug, "description": "ClinPGx: drugtwo \u2014 text two", "significance": "pharmgkb_loe_3"}])
    [f] = out["findings"]
    assert (f["label"], f["condition"], len(f["details"])) == ("drug_response", "drugone; drugtwo", 2)
    assert f["significance"] == "Best evidence level: 1A"


def test_overall_entry_that_is_not_about_disease_is_explained():
    checked = [{"rsid": "rs9", "gene": "G", "name": "n", "chromosome": "1", "position": 5, "normal": "A",
                "risk": "G", "kind": "disease", "inheritance": ["AD"], "note": "", "source": ""}]
    data = {**copy.deepcopy(BASE), "annotations": [{**ROW, "clinvar_aggregate": "drug response"}]}
    out = report.build(data, ancestry.Scan(total=1), checked, CLINGEN, "d", frozenset(), {"rs9": 0.02})
    [f] = out["findings"]
    assert (f["label"], f["stars"]) == ("possible_at_risk", 1)
    assert "drug response" in f["significance"] and "Pathogenic" in f["significance"]
    assert (f["population_frequency"], f["reliability"]) == (0.02, "higher")


def test_unread_important_position_says_unknown():
    out = build(high_value_no_calls=[{"rsid": "rs7", "gene": "R", "note": "n", "reason": ""}])
    assert out["not_checked"][0]["reason"] == "no_call"
    assert "unknown" in out["not_checked"][0]["message"].lower()


DRUG = {"source": "pharmgkb", "clinvar_aggregate": "", "condition": "", "description": "ClinPGx: drugone \u2014 text"}


def test_unsupported_drug_links_are_counted_and_never_shown_as_findings():
    out = build([{**DRUG, "significance": "pharmgkb_loe_4"}])
    assert out["findings"] == []
    assert [n["count"] for n in out["notices"] if n["code"] == "drug_links_unsupported"] == [1]


@pytest.mark.parametrize("row,weak", [
    ({**DRUG, "significance": "pharmgkb_loe_1a"}, False),
    ({**DRUG, "significance": "pharmgkb_loe_2b"}, False),
    ({**DRUG, "significance": "pharmgkb_loe_3"}, True),
    ({"source": "gwas", "clinvar_aggregate": "", "trait": "height"}, True),
    ({"clinvar_aggregate": "Uncertain significance"}, True),
    ({"clinvar_aggregate": "risk factor", "aggregate_review_status": "no assertion criteria provided"}, True),
    ({"clinvar_aggregate": "Conflicting classifications of pathogenicity"}, False),
    ({}, False),
    ({"aggregate_review_status": "no assertion criteria provided"}, False),
])
def test_weak_evidence_is_marked(row, weak):
    [f] = build([row])["findings"]
    assert f["weak"] is weak


def test_low_penetrance_is_explained():
    [f] = build([{"clinvar_aggregate": "Pathogenic/Pathogenic, low penetrance"}])["findings"]
    assert f["label"] == "possible_carrier" and "low penetrance" in f["label_reason"]
    [f] = build([{}])["findings"]
    assert "low penetrance" not in f["label_reason"]


def test_strong_results_come_before_weak_ones_with_the_same_label():
    rows = [{**DRUG, "significance": "pharmgkb_loe_3", "gene": "A"},
            {**DRUG, "significance": "pharmgkb_loe_1a", "gene": "Z", "rsid": "rs10", "position": 6}]
    assert [f["gene"] for f in build(rows)["findings"]] == ["Z", "A"]


def test_known_chip_errors_lower_reliability():
    findings = build([{"allele_frequency": 0.2}])["findings"]
    report.flag_miscalls(findings, {})
    assert (findings[0]["reliability"], findings[0]["known_chip_error"]) == ("higher", None)
    report.flag_miscalls(findings, {"rs9": "Likely miscall in Ancestry data"})
    assert findings[0]["reliability"] == "low" and "clinical lab test" in findings[0]["reliability_reason"]
