"""Eight well-studied traits, each with the published share of people who have it.

Percentages are worked out from counts printed in the cited paper. Where no counts
were found, `percent` is None and the result is words only. Letters are on the
GRCh37 forward strand, as in the AncestryDNA file.
"""

from __future__ import annotations

PUBMED = "https://pubmed.ncbi.nlm.nih.gov/"
PMC = "https://pmc.ncbi.nlm.nih.gov/articles/"

# rsid -> chromosome, GRCh37 position, the only letters expected
MARKERS = {
    "rs12913832": ("15", 28365618, "AG"),
    "rs17822931": ("16", 48258198, "CT"),
    "rs713598": ("7", 141673345, "CG"),
    "rs1726866": ("7", 141672705, "GA"),
    "rs10246939": ("7", 141672604, "TC"),
    "rs671": ("12", 112241766, "GA"),
    "rs4481887": ("1", 248496863, "AG"),
    "rs10427255": ("2", 146125523, "CT"),
    "rs4988235": ("2", 136608646, "GA"),
    "rs1805006": ("16", 89985918, "CA"),
    "rs1805007": ("16", 89986117, "CT"),
    "rs1805008": ("16", 89986144, "CT"),
    "rs1805009": ("16", 89986546, "GC"),
}
# The four MC1R variants Duffy et al. 2004 call strong: Asp84Glu, Arg151Cys, Arg160Trp, Asp294His.
RED_HAIR = {"rs1805006": "A", "rs1805007": "T", "rs1805008": "T", "rs1805009": "C"}
# TAS2R38 taster form (PAV). The gene is on the reverse strand, so these are complements.
TASTER = {"rs713598": "G", "rs1726866": "G", "rs10246939": "C"}


def _share(have: int, total: int) -> int:
    return round(100 * have / total)


# One marker each: genotype -> (result, people with the trait, people with this genotype)
SINGLE = [
    {
        "id": "eye_color", "name": "Blue eyes", "rsid": "rs12913832", "effect": "large", "all": (1470, 3168),
        "percent_of": "have blue eyes",
        "genotypes": {"GG": ("Blue eyes more likely", 1394, 1932),
                      "AG": ("Blue eyes unlikely", 74, 1063),
                      "AA": ("Blue eyes very unlikely", 2, 173)},
        "group": "Australian twins and their families, mostly of northern European descent",
        "about": "This one position has the biggest known effect on blue versus brown eyes. Other genes matter too.",
        "caution": "Blue eyes are much rarer outside Europe, so these numbers may not fit someone with other ancestry.",
        "sources": [("Sturm et al. 2008, Table 4", PMC + "PMC2427173/")],
    },
    {
        "id": "alcohol_flush", "name": "Alcohol flush", "rsid": "rs671", "effect": "large", "all": (599, 1155),
        "percent_of": "go red in the face after a beer",
        "genotypes": {"GG": ("Flushing from this gene unlikely", 106, 578),
                      "AG": ("Flushing likely", 396, 473),
                      "AA": ("Flushing very likely", 97, 104)},
        "group": "Japanese hospital visitors without cancer, who described their own flushing",
        "about": "The A letter slows the breakdown of alcohol, which lets an irritating by-product build up.",
        "caution": "The A letter is rare outside East Asia. People without it can still flush for other reasons.",
        "sources": [("Oze et al. 2010, Table 4", PMC + "PMC11159847/")],
    },
    {
        "id": "asparagus_smell", "name": "Smelling asparagus in urine", "rsid": "rs4481887", "effect": "small",
        "all": (3002, 4737), "percent_of": "can smell it",
        "genotypes": {"GG": ("Slightly less likely to smell it", 1458, 2572),
                      "AG": ("Slightly more likely to smell it", 1313, 1853),
                      "AA": ("Slightly more likely to smell it", 231, 312)},
        "group": "23andMe customers of northern European descent, by online survey",
        "about": "Some people can't smell the change asparagus makes to urine. This marker is near a group of smell genes.",
        "caution": "Other surveys found quite different overall shares, so treat the numbers as rough.",
        "sources": [("Eriksson et al. 2010, Table 9", PMC + "PMC2891811/")],
    },
    {
        "id": "light_sneeze", "name": "Sneezing in bright light", "rsid": "rs10427255", "effect": "small",
        "all": (1748, 5388), "percent_of": "sneeze in bright light",
        "genotypes": {"CC": ("Slightly more likely", 453, 1130),
                      "CT": ("About average", 849, 2644),
                      "TT": ("Slightly less likely", 446, 1614)},
        "group": "23andMe customers of northern European descent, by online survey",
        "about": "Some people sneeze when they step into bright sun. How this marker is involved is not known.",
        "caution": "Not studied well in other groups.",
        "sources": [("Eriksson et al. 2010, Table 10", PMC + "PMC2891811/")],
    },
]


def needed() -> set[str]:
    return set(MARKERS)


def _read(rsid: str, calls: dict) -> dict:
    """One marker. Only a clean call at the right place with expected letters is `read`."""
    chrom, pos, letters = MARKERS[rsid]
    found = calls.get(rsid)
    if not found:
        return {"rsid": rsid, "genotype": None, "status": "not_on_chip"}
    if len(found) > 1:
        return {"rsid": rsid, "genotype": None, "status": "cant_interpret"}
    c, p, a1, a2 = next(iter(found))
    if "0" in (a1, a2):
        return {"rsid": rsid, "genotype": None, "status": "not_read"}
    ok = (c, p) == (chrom, pos) and {a1, a2} <= set(letters)
    return {"rsid": rsid, "genotype": "".join(sorted(a1 + a2)), "status": "read" if ok else "cant_interpret"}


def _item(base: dict, markers: list[dict], result: str | None, percent: int | None = None,
          overall: int | None = None, extra: str = "") -> dict:
    ready = result is not None
    return {
        "id": base["id"], "name": base["name"], "status": "ready" if ready else "unknown",
        "result": result if ready else "Unknown",
        "percent": percent if ready else None, "overall_percent": overall if ready else None,
        "percent_of": base.get("percent_of") if ready and percent is not None else None,
        "effect": base["effect"], "group": base["group"],
        "sample_size": base["all"][1] if base.get("all") else base.get("sample_size"),
        "explanation": base["about"] + (f" {extra}" if extra else ""),
        "caution": base["caution"], "markers": markers,
        "sources": [{"title": t, "url": u} for t, u in base["sources"]],
    }


def _single(base: dict, calls: dict) -> dict:
    marker = _read(base["rsid"], calls)
    if marker["status"] != "read":
        return _item(base, [marker], None)
    result, have, total = base["genotypes"][marker["genotype"]]
    return _item(base, [marker], result, _share(have, total), _share(*base["all"]))


def _bitter(calls: dict) -> dict:
    base = {
        "id": "bitter_taste", "name": "Tasting PTC, a bitter test chemical", "effect": "large", "all": (157, 264),
        "percent_of": "can taste it",
        "group": "Volunteers in Jodhpur, India, using a paper taste strip",
        "about": "Three positions in one taste gene decide most of this. PTC is similar to bitter compounds in "
                 "cabbage and broccoli, but tasting it does not decide which foods you like.",
        "caution": "The study regrouped its taste scores afterward, so the numbers are rough. "
                   "An earlier American study also found that most people with two non-taster copies can't taste it.",
        "sources": [("TAS2R38 study in Jodhpur, Table 3a", PMC + "PMC13818828/"),
                    ("Kim et al. 2003, the original study", PUBMED + "12595690/")],
    }
    markers = [_read(r, calls) for r in TASTER]
    if any(m["status"] != "read" for m in markers):
        return _item(base, markers, None)
    copies = {m["genotype"].count(TASTER[m["rsid"]]) for m in markers}
    if len(copies) != 1:
        return _item(base, markers, None, extra="Your three letters form a rarer combination the study did not count.")
    result, have, total = {0: ("Probably can't taste it", 20, 103), 1: ("Probably can taste it", 112, 133),
                           2: ("Probably can taste it", 25, 28)}[copies.pop()]
    return _item(base, markers, result, _share(have, total), _share(*base["all"]))


def _earwax(calls: dict) -> dict:
    base = {
        "id": "earwax", "name": "Earwax type", "effect": "large", "sample_size": None,
        "group": "First shown in Japanese volunteers, then compared across many populations",
        "about": "This one position decides earwax type for nearly everyone. Two T letters mean dry; one or none means wet.",
        "caution": "The counts were not in the part of the paper that could be checked, so no percentage is shown. "
                   "A rare deletion causes a few exceptions.",
        "sources": [("Yoshiura et al. 2006", PUBMED + "16444273/")],
    }
    marker = _read("rs17822931", calls)
    result = None if marker["status"] != "read" else "Very likely dry" if marker["genotype"] == "TT" else "Very likely wet"
    return _item(base, [marker], result)


def _lactose(calls: dict) -> dict:
    base = {
        "id": "lactose", "name": "Digesting milk sugar as an adult", "effect": "depends on ancestry", "sample_size": None,
        "group": "Finnish families and 236 people from four populations",
        "about": "One A letter is usually enough to keep making lactase, the enzyme that digests milk sugar.",
        "caution": "This marker does not explain milk digestion well in much of Africa, the Middle East and parts of "
                   "Asia, where other variants matter. Not making lactase also doesn't always cause symptoms.",
        "sources": [("Enattah et al. 2002", PUBMED + "11788828/"),
                    ("Itan et al. 2010, on other populations", PUBMED + "20144208/"),
                    ("Gallego Romero et al. 2012, on South Asia", PUBMED + "21836184/")],
    }
    marker = _read("rs4988235", calls)
    if marker["status"] != "read":
        return _item(base, [marker], None)
    if "A" in marker["genotype"]:
        return _item(base, [marker], "Likely keeps digesting it")
    return _item(base, [marker], "May digest it less well with age",
                 extra="The file shows no A letter. In Europeans that usually means lactase fades after childhood. "
                       "In other groups it is much less certain.")


def _red_hair(calls: dict) -> dict:
    base = {
        "id": "red_hair", "name": "Red hair", "effect": "medium", "sample_size": 2331,
        "percent_of": "have red hair",
        "group": "Australian twins and their families, mostly of northern European descent",
        "about": "Red hair usually needs two strong variants in one gene, MC1R. This checks the four most common strong ones.",
        "caution": "Rarer variants are not checked. Two different variants may sit on the same copy, which a chip "
                   "can't show. These studies say little about people without European ancestry.",
        "sources": [("Duffy et al. 2004", PUBMED + "14709592/"),
                    ("Morgan et al. 2018, UK Biobank", PMC + "PMC6288091/")],
    }
    markers = [_read(r, calls) for r in RED_HAIR]
    copies = sum(m["genotype"].count(RED_HAIR[m["rsid"]]) for m in markers if m["status"] == "read")
    if copies >= 2:
        # Published share for two strong variants. The abstract gives no overall share to compare with.
        return _item(base, markers, "Red hair more likely", 67)
    if any(m["status"] != "read" for m in markers):
        return _item(base, markers, None)
    if copies == 1:
        return _item(base, markers, "Red hair unlikely, but you may carry it", extra="The file shows one strong variant.")
    return _item(base, markers, "Red hair unlikely", extra="None of the four strong variants was found.")


def analyze(calls: dict[str, set[tuple[str, int, str, str]]]) -> list[dict]:
    """calls is Scan.calls for the markers in needed()."""
    single = {b["id"]: _single(b, calls) for b in SINGLE}
    return [single["eye_color"], _earwax(calls), _bitter(calls), single["alcohol_flush"],
            _lactose(calls), _red_hair(calls), single["asparagus_smell"], single["light_sneeze"]]
