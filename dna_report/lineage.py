"""Place the maternal (mitochondrial) line on PhyloTree Build 17.

The tree is read from a local folder (data/phylotree) and never copied into the code.
A position that was not tested or not read is unknown. It never counts as the reference.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from functools import lru_cache
from pathlib import Path

LENGTH = 16569
SNP = re.compile(r"^(\d+)([ACGT])!*$")  # insertions and deletions do not match
ROOT_CHILD = "L1'2'3'4'5'6"  # its XML child L0 is the other side of the true root
MIN_INFORMATIVE = 50  # our own floor, not a published one
# Real samples carry private changes, so the fit is rarely perfect. Branches within this share
# of the misfit count as equally good. A perfect fit has no misfit, so only exact ties count.
# Chosen on fake data with random letter errors. It is not part of Haplogrep.
NEAR_TIE = 0.25
# A named branch needs this many more readings for it than against it, counted from the branch
# down to the best fit. So two wrong readings cannot invent a branch. Our own rule.
CONFIRMING = 3
FEW_INFORMATIVE = 1000  # below this, a result with any conflict is labelled low
MAX_UNEXPECTED = 0.05  # share of letters unknown to the tree that means wrong strand or build

SOURCES = [
    {"title": "PhyloTree Build 17 in Haplogrep format",
     "url": "https://github.com/genepi/phylotree-rcrs-17"},
    {"title": "Haplogrep: Kulczynski measure",
     "url": "https://haplogrep.readthedocs.io/en/latest/kulczynski/"},
    {"title": "Schoenherr et al., Haplogrep 3, Nucleic Acids Research 2023",
     "url": "https://pubmed.ncbi.nlm.nih.gov/37070190/"},
]

MEANING = (
    "This follows only one line: your mother's mother's mother's line, back through time. "
    "It is one of very many ancestors. It is not an ethnicity result and it says nothing "
    "about health. The tree dates from 2016, so newer services may use different names."
)


class _Tree:
    def __init__(self, folder: Path):
        self.ref = "".join((folder / "rcrs.fasta").read_text("utf-8").split()[1:]).upper()
        if len(self.ref) != LENGTH:
            raise ValueError("unexpected reference length")
        yaml = (folder / "tree.yaml").read_text("utf-8")
        version = re.search(r"^version:\s*(\S+)", yaml, re.M)
        self.version = f"PhyloTree Build 17 (file version {version[1] if version else 'not stated'})"
        block = re.search(r"^hotspots:\n((?:\s+-.*\n)+)", yaml, re.M)
        hot = {int(n) for n in re.findall(r'"(\d+)', block[1])} if block else set()

        # weights.txt: change, weight, then other columns that are not used here.
        weights: dict[str, float] = {}
        for line in (folder / "weights.txt").read_text("utf-8").splitlines():
            parts = line.split("\t")
            if len(parts) > 1:
                weights[parts[0]] = float(parts[1])

        # Known letters at each position that changes somewhere in the tree.
        self.letters: dict[int, set[str]] = {}
        xml_path: dict[str, tuple[str, ...]] = {}
        # name -> ((position, letter, weight), ...) for every difference from rCRS
        self.variants: dict[str, tuple[tuple[int, str, float], ...]] = {}

        def walk(element: ET.Element, above: tuple[str, ...], state: dict[int, str]) -> None:
            name = element.get("name")
            state = dict(state)
            for poly in element.findall("details/poly"):
                match = SNP.match((poly.text or "").strip())
                if not match or int(match[1]) in hot:
                    continue
                pos, base = int(match[1]), match[2]
                self.letters.setdefault(pos, {self.ref[pos - 1]}).add(base)
                if base == self.ref[pos - 1]:
                    state.pop(pos, None)
                else:
                    state[pos] = base
            xml_path[name] = (*above, name)
            self.variants[name] = tuple(
                (p, b, weights.get(f"{p}{b}", weights.get(f"{p}{b}!", 0.0))) for p, b in state.items())
            for child in element.findall("haplogroup"):
                walk(child, xml_path[name], state)

        for top in ET.parse(folder / "tree.xml").getroot().findall("haplogroup"):
            walk(top, (), {})
        self.weights = weights
        self.paths = _ancestry(xml_path)


def _ancestry(xml_path: dict[str, tuple[str, ...]]) -> dict[str, tuple[str, ...]]:
    """Each branch's ancestors in human order, oldest first.

    The XML is rooted at the reference (H2a2a1), so the chain from the XML root to
    L1'2'3'4'5'6 runs backwards in time. The true root lies between that node and L0.
    So a branch's real ancestors are that chain reversed, down to where the branch
    leaves it, followed by the rest of its XML path. L0 and below start at L0.
    Without that node or L0 the order cannot be derived, and no paths are returned.
    """
    spine = xml_path.get(ROOT_CHILD)
    if not spine or xml_path.get("L0", ())[:-1] != spine:
        return {}
    out = {}
    for name, path in xml_path.items():
        shared = 0
        while shared < min(len(path), len(spine)) and path[shared] == spine[shared]:
            shared += 1
        if path[: len(spine) + 1] == (*spine, "L0"):
            out[name] = path[len(spine):]
        else:
            out[name] = (*reversed(spine[shared - 1:]), *path[shared:])
    return out


@lru_cache(maxsize=2)
def _load(folder: str, stamp: tuple[int, ...]) -> _Tree:
    return _Tree(Path(folder))


def _result(status: str, reason: str, **extra) -> dict:
    return {"status": status, "reason": reason, "haplogroup": None, "path": [], "possible_haplogroup": None, "quality": 0.0,
            "quality_label": "none", "markers_tested": 0, "informative_tested": 0,
            "supporting": [], "conflicting": [], "alternatives": [], "meaning": MEANING,
            "tree_version": "", "sources": [dict(s) for s in SOURCES], **extra}


def _calls(rows: list) -> dict[int, str]:
    """Position -> one letter. Unread, I/D, mixed and contradicting calls are left out."""
    seen: dict[int, set[str]] = {}
    for _, chrom, pos, a1, a2 in rows:
        if chrom != "MT" or not 1 <= pos <= LENGTH or "0" in (a1, a2):
            continue
        # A mixed or I/D call is recorded as such, so it also cancels a duplicate row.
        seen.setdefault(pos, set()).add(a1 if a1 == a2 and a1 in "ACGT" else "?")
    return {p: next(iter(s)) for p, s in seen.items() if len(s) == 1 and s != {"?"}}


def _score(found: float, expected: float, sample: float) -> float:
    """Kulczynski: the mean of found/expected and found/sample."""
    return ((found / expected if expected else 1.0) + (found / sample if sample else 1.0)) / 2


def _confirmed(tree: _Tree, path: list[str], letters: dict[int, str]) -> int:
    """How many names of the path, from the oldest, are backed by enough readings."""
    states = [{p: b for p, b, _ in tree.variants[n]} for n in path]
    net = 0
    for depth in range(len(path) - 1, 0, -1):
        above, here = states[depth - 1], states[depth]
        for pos in above.keys() | here.keys():
            old, new = (s.get(pos, tree.ref[pos - 1]) for s in (above, here))
            if old != new and pos in letters:
                net += (letters[pos] == new) - (letters[pos] == old)
        if net >= CONFIRMING:
            return depth + 1
    return 1


def analyze(rows: list, folder: Path) -> dict:
    """Place the MT rows (rsid, chromosome, position, allele1, allele2) on the tree."""
    folder = Path(folder)
    try:
        stamp = tuple((folder / n).stat().st_mtime_ns
                      for n in ("tree.xml", "weights.txt", "rcrs.fasta", "tree.yaml"))
        tree = _load(str(folder.resolve()), stamp)
    except (OSError, ValueError, ET.ParseError):
        return _result("unknown", "The tree files are missing or unreadable, so the maternal line "
                       "was not checked.")
    if not tree.paths:
        return _result("unknown", "The tree file does not have the expected shape.",
                       tree_version=tree.version)

    calls = {p: b for p, b in _calls(rows).items() if tree.ref[p - 1] != "N"}
    informative = {p: b for p, b in calls.items() if p in tree.letters}
    counts = {"markers_tested": len(calls), "informative_tested": len(informative),
              "tree_version": tree.version}
    if not calls:
        return _result("unknown", "The file has no readable mitochondrial (MT) results.", **counts)
    unexpected = sum(b not in tree.letters.get(p, {tree.ref[p - 1]}) for p, b in calls.items())
    if unexpected > MAX_UNEXPECTED * len(calls):
        return _result("unknown", "Many mitochondrial letters match neither the reference nor any "
                       "known change. The strand or reference may differ, so nothing was placed.",
                       **counts)
    if len(informative) < MIN_INFORMATIVE:
        return _result("unknown", "Too few of the positions that separate branches were read.",
                       **counts)

    sample = sum(tree.weights.get(f"{p}{b}", tree.weights.get(f"{p}{b}!", 0.0))
                 for p, b in informative.items() if b != tree.ref[p - 1])
    scores = {}
    for name, variants in tree.variants.items():
        found = expected = 0.0
        for pos, base, weight in variants:
            letter = informative.get(pos)
            if letter is not None:
                expected += weight
                if letter == base:
                    found += weight
        scores[name] = _score(found, expected, sample)
    best = max(scores.values())
    ties = [n for n, s in scores.items() if s >= best - NEAR_TIE * (1 - best) - 1e-9]

    # The deepest branch that every equally good answer shares.
    path = []
    for level in zip(*(tree.paths[n] for n in ties)):
        if len(set(level)) != 1:
            break
        path.append(level[0])
    if best < 0.5 or not path:
        return _result("unknown", "The letters that were read do not point to one branch.", **counts)
    # Only the well-backed part is the answer. The rest is offered as a less certain guess.
    full, path = path, path[:_confirmed(tree, path, informative)]
    name = path[-1]
    if len(path) == 1:
        return _result("unknown", "Too few readings back any one branch, so none is named.",
                       possible_haplogroup=full[-1] if len(full) > 1 else None, **counts)

    expects = {p: b for p, b, _ in tree.variants[name]}
    guess = {p: b for p, b, _ in tree.variants[full[-1]]}
    tied_letters = {(p, b) for n in ties for p, b, _ in tree.variants[n]}
    supporting, conflicting = [], []
    for pos in sorted(informative):
        found, expected = informative[pos], expects.get(pos, tree.ref[pos - 1])
        entry = {"position": pos, "found": found, "expected": expected}
        if found == expected:
            if pos in expects:
                supporting.append(entry)
        elif found != guess.get(pos, tree.ref[pos - 1]) and (pos, found) not in tied_letters:
            conflicting.append(entry)

    ranked = sorted((n for n in scores if n != name), key=lambda n: (-scores[n], len(tree.paths[n]), n))
    reason = ("Placed on the tree." if len(ties) == 1 else
              "Several branches fit equally well with the positions read. "
              "This is the deepest branch they share.")
    if len(full) > len(path):
        reason += f" Fewer than {CONFIRMING} readings back anything more specific."
    label = "high" if best >= 0.9 else "medium" if best >= 0.8 else "low"
    if conflicting and len(informative) < FEW_INFORMATIVE:
        label = "low"
        reason += (" Few positions were read and some do not fit, so this placement could be "
                   "on the wrong branch.")
    return _result(
        "ready", reason, haplogroup=name, path=path,
        possible_haplogroup=full[-1] if len(full) > len(path) else None, quality=round(best, 3),
        quality_label=label,
        supporting=supporting, conflicting=conflicting,
        alternatives=[{"haplogroup": n, "quality": round(scores[n], 3)} for n in ranked[:5]], **counts)
