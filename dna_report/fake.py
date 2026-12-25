"""Make a fake AncestryDNA file (GRCh37, forward strand). No real person's data."""

from __future__ import annotations

from pathlib import Path

MARKER = "#SYNTHETIC TEST DATA - NOT A REAL PERSON"

HEADER = f"""#AncestryDNA raw data download
{MARKER}
#Data was collected using AncestryDNA array version: V2.0
#Data is formatted using AncestryDNA converter version: V1.0
#Genotypes are reported on the forward strand, human reference build 37.1
rsid\tchromosome\tposition\tallele1\tallele2
"""

# rsid, Ancestry chromosome code, GRCh37 position, allele1, allele2
ROWS: list[tuple[str, str, int, str, str]] = [
    ("rs1800562", "6", 26093141, "G", "A"),      # HFE: one copy, recessive
    ("rs28929474", "14", 94844947, "T", "T"),    # SERPINA1: two copies, recessive
    ("rs34637584", "12", 40734202, "G", "A"),    # LRRK2: one copy, dominant
    ("rs334", "11", 5248232, "T", "A"),          # HBB: one copy, recessive
    ("rs36053993", "1", 45797228, "C", "T"),     # MUTYH: one copy, recessive
    ("rs6025", "1", 169519049, "C", "T"),        # F5: one copy, reference is the risk letter
    ("rs1050828", "23", 153764217, "C", "T"),    # G6PD: one of two letters, X-linked
    ("rs5742904", "2", 21229160, "C", "C"),      # APOB: normal
    ("rs3918290", "1", 97915614, "C", "C"),      # DPYD: normal
    ("rs1799963", "11", 46761055, "0", "0"),     # F2: not read
    ("rs113993960", "7", 117199645, "I", "D"),   # CFTR F508del: indel code
    ("rs80357906", "17", 41209080, "I", "I"),    # BRCA1 5382insC: indel code
    ("rs387906309", "15", 72638921, "D", "D"),   # HEXA: indel code
    ("rs4244285", "10", 96541616, "G", "A"),     # CYP2C19*2: drug response
    ("rs1799853", "10", 96702047, "C", "C"),     # CYP2C9*2: normal
    ("rs1057910", "10", 96741053, "A", "A"),     # CYP2C9*3: normal
    ("rs4149056", "12", 21331549, "T", "C"),     # SLCO1B1*5: drug response
    ("rs9923231", "16", 31107689, "T", "T"),     # VKORC1: drug response
    ("rs1801133", "1", 11856378, "G", "A"),      # MTHFR
    ("rs1801131", "1", 11854476, "T", "T"),      # MTHFR
    ("rs429358", "19", 45411941, "T", "C"),      # APOE; rs7412 is left out on purpose
    ("rs4680", "22", 19951271, "G", "A"),        # COMT, helps detect the build
    ("rs12913832", "15", 28365618, "A", "G"),    # eye color
    ("rs17822931", "16", 48258198, "C", "C"),    # earwax
    ("rs713598", "7", 141673345, "C", "G"),      # bitter taste, three positions
    ("rs1726866", "7", 141672705, "A", "G"),
    ("rs10246939", "7", 141672604, "C", "T"),
    ("rs671", "12", 112241766, "G", "G"),        # alcohol flush
    ("rs4988235", "2", 136608646, "A", "G"),     # lactose
    ("rs10427255", "2", 146125523, "C", "C"),    # light sneeze; red hair markers are left out on purpose
]


def write(path: Path, rows: list[tuple[str, str, int, str, str]] | None = None) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "".join("\t".join(map(str, r)) + "\n" for r in (ROWS if rows is None else rows))
    path.write_text(HEADER + body, encoding="utf-8")
    return path
