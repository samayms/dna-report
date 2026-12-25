"""The fixed-version maternal tree download. No test here uses the network."""

import hashlib

import pytest

from dna_report import cli


@pytest.fixture
def tree(monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "PHYLOTREE", tmp_path)
    monkeypatch.setattr(cli, "PHYLOTREE_FILES", {"tree.xml": hashlib.sha256(b"good").hexdigest()})
    return tmp_path


def test_expected_file_is_kept_and_not_fetched_again(monkeypatch, tree):
    calls = []
    monkeypatch.setattr(cli, "download", lambda url, path: (calls.append(url), path.write_bytes(b"good")))
    cli.update_phylotree()
    cli.update_phylotree()
    assert (tree / "tree.xml").read_bytes() == b"good" and len(calls) == 1


def test_unexpected_file_is_refused_and_the_old_one_kept(monkeypatch, tree):
    (tree / "tree.xml").write_bytes(b"old")
    monkeypatch.setattr(cli, "download", lambda url, path: path.write_bytes(b"changed"))
    with pytest.raises(cli.Stop):
        cli.update_phylotree()
    assert [p.name for p in tree.iterdir()] == ["tree.xml"] and (tree / "tree.xml").read_bytes() == b"old"
