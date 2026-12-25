"""Maternal line tests. All rows are built at test time from the local tree."""

from __future__ import annotations

import random
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from dna_report.lineage import analyze

FOLDER = Path(__file__).resolve().parents[1] / "data" / "phylotree"
NAMES = ["H1a", "H5", "H2a2a1", "L0a1", "L2a1", "L3e", "M1a", "M7b", "U5a1", "K1a", "B4a", "B5",
         "D4a", "D5", "J1c", "T2b", "A2"]


def test_missing_folder_is_unknown(tmp_path):
    result = analyze([("x", "MT", 73, "G", "G")], tmp_path / "nowhere")
    assert result["status"] == "unknown" and result["reason"]
    assert result["haplogroup"] is None and result["path"] == []


@pytest.fixture(scope="module")
def tree():
    """A separate walk of the XML, so the tests do not reuse the code they test."""
    ref = "".join((FOLDER / "rcrs.fasta").read_text().split()[1:])
    states, chains, informative = {}, {}, set()

    def walk(element, above, state):
        state = dict(state)
        for poly in element.findall("details/poly"):
            m = re.fullmatch(r"(\d+)([ACGT])!*", poly.text.strip())
            if m:
                state[int(m[1])] = m[2]
                informative.add(int(m[1]))
        name = element.get("name")
        states[name], chains[name] = state, [*above, name]
        for child in element.findall("haplogroup"):
            walk(child, chains[name], state)

    walk(ET.parse(FOLDER / "tree.xml").getroot().find("haplogroup"), [], {})
    informative -= {309, 315, 523, 524, 3107, 16182, 16183, 16193, 16519}

    # Human-order ancestors: undirected tree walked from between L0 and its neighbour.
    links = {n: set() for n in chains}
    for chain in chains.values():
        if len(chain) > 1:
            links[chain[-1]].add(chain[-2])
            links[chain[-2]].add(chain[-1])
    top = "L1'2'3'4'5'6"
    ancestors = {}
    todo = [("L0", top, []), (top, "L0", [])]
    while todo:
        name, came, above = todo.pop()
        ancestors[name] = [*above, name]
        todo += [(n, name, ancestors[name]) for n in links[name] if n != came]
    return ref, states, sorted(informative), ancestors


def fake_rows(tree, name, positions=None):
    ref, states = tree[0], tree[1]
    positions = range(1, len(ref) + 1) if positions is None else positions
    rows = []
    for p in positions:
        base = states[name].get(p, ref[p - 1])
        if base != "N":
            rows.append((f"fake{p}", "MT", p, base, base))
    return rows


def complement(rows):
    swap = str.maketrans("ACGT", "TGCA")
    return [(r, c, p, a.translate(swap), b.translate(swap)) for r, c, p, a, b in rows]


@pytest.mark.databases
@pytest.mark.skipif(not (FOLDER / "tree.xml").exists(), reason="tree not downloaded")
class TestWithTree:
    @pytest.mark.parametrize("name", NAMES)
    def test_all_positions(self, tree, name):
        result = analyze(fake_rows(tree, name), FOLDER)
        assert result["status"] == "ready"
        assert result["path"] == tree[3][result["haplogroup"]]
        assert result["haplogroup"] in tree[3][name]
        # The exact name may rest on one or two readings, so it can be the less certain guess.
        assert (result["possible_haplogroup"] or result["haplogroup"]) == name
        assert result["quality"] == 1 and result["conflicting"] == []

    @pytest.mark.parametrize("name", NAMES)
    def test_random_200_is_never_a_wrong_branch(self, tree, name):
        for seed in range(5):
            rows = fake_rows(tree, name, random.Random(seed).sample(tree[2], 200))
            result = analyze(rows, FOLDER)
            if result["status"] == "ready":
                assert result["haplogroup"] in tree[3][name]

    def test_a_few_odd_letters_do_not_move_the_branch(self, tree):
        for i, name in enumerate(NAMES):
            rows = fake_rows(tree, name)
            for j in random.Random(i).sample([p - 1 for p in tree[2] if p < 3000], 2):
                other = "A" if rows[j][3] != "A" else "G"
                rows[j] = (*rows[j][:3], other, other)
            result = analyze(rows, FOLDER)
            if result["status"] == "ready":
                assert result["haplogroup"] in tree[3][name]

    def test_two_wrong_letters_never_invent_a_branch(self, tree):
        rng = random.Random(3)
        for name in rng.sample(sorted(tree[1]), 60):
            rows = fake_rows(tree, name, sorted(rng.sample(tree[2], 400)))
            for i in rng.sample(range(len(rows)), 2):
                other = rng.choice([b for b in "ACGT" if b != rows[i][3]])
                rows[i] = (*rows[i][:3], other, other)
            result = analyze(rows, FOLDER)
            if result["status"] == "ready":
                assert result["haplogroup"] in tree[3][name], name

    def test_sparse_result_with_conflicts_is_labelled_low(self, tree):
        positions = random.Random(0).sample(tree[2], 200) + [73, 11467, 12308, 12372]
        rows = fake_rows(tree, "U5a1", sorted(set(positions)))
        rows = [(*r[:3], "A", "A") if r[2] == 73 else r for r in rows]
        result = analyze(rows, FOLDER)
        assert result["conflicting"] and result["quality_label"] == "low"

    def test_ancestry_order(self, tree):
        path = analyze(fake_rows(tree, "H1a"), FOLDER)["path"]
        order = [path.index(n) for n in ("L3", "N", "R", "HV", "H")]
        assert order == sorted(order)

    def test_missing_data_is_not_reference(self, tree):
        # Only positions where H2a2a1 and H1a agree with the reference: nothing to tell them apart.
        same = [p for p in tree[2] if p not in tree[1]["H1a"]][:400]
        result = analyze(fake_rows(tree, "H1a", same), FOLDER)
        if result["status"] == "ready":
            assert result["haplogroup"] in tree[3]["H1a"]
        few = analyze(fake_rows(tree, "H2a2a1", tree[2][:10]), FOLDER)
        assert few["status"] == "unknown" and few["informative_tested"] == 10

    def test_unread_indel_and_mixed_calls(self, tree):
        rows = fake_rows(tree, "U5a1")
        full = analyze(rows, FOLDER)
        bad = [("0", "0"), ("I", "I"), ("D", "D"), ("A", "G")]
        changed = [(*r[:3], *bad[i % 4]) for i, r in enumerate(rows[:400])] + rows[400:]
        result = analyze(changed, FOLDER)
        assert result["markers_tested"] == full["markers_tested"] - 400
        assert result["haplogroup"] in tree[3]["U5a1"]
        # A second row that disagrees makes the position unread.
        r = rows[1000]
        other = "A" if r[3] != "A" else "G"
        twice = analyze(rows + [(*r[:3], other, other)], FOLDER)
        assert twice["markers_tested"] == full["markers_tested"] - 1

    def test_no_mt_rows(self):
        result = analyze([("rs1", "1", 1000, "A", "A")], FOLDER)
        assert result["status"] == "unknown" and result["markers_tested"] == 0

    @pytest.mark.parametrize("name", ["H2a2a1", "L0a1", "D4a"])
    def test_wrong_strand(self, tree, name):
        for positions in (None, random.Random(1).sample(tree[2], 200)):
            result = analyze(complement(fake_rows(tree, name, positions)), FOLDER)
            assert result["status"] == "unknown" and result["haplogroup"] is None
