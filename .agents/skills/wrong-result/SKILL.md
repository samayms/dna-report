---
name: wrong-result
description: Fixes a wrong, missing or misleading DNA result. Use when a label, status, star count, genotype, frequency or reliability looks wrong, or an expected variant is missing.
---
Never open the owner's DNA file or real reports. Work from a fake file.

1. State what was shown, what was expected, and the rsID. Do not ask for the
   owner's genotype. Ask which status or label looked wrong.
2. Reproduce it by adding the case to a test that uses `dna_report/fake.py`.
3. Find the first place it goes wrong, in this order: fake file row,
   `ancestry.py`, allelix JSON, ClinVar or ClinGen data, `labels.py`,
   `report.py`, UI.
4. Check these known traps:
   - The GRCh37 reference letter is the risk allele (Factor V Leiden).
   - An `I` or `D` call, or a `0`, treated as a letter.
   - Ancestry chromosomes: 23 = X, 24 = Y, 25 = shared X/Y region, 26 = MT.
   - A gene with both one-copy and two-copy conditions.
   - Two different variants in the same recessive gene.
   - A missing frequency treated as common.
5. Confirm the medical fact in ClinVar or ClinGen, not from memory. Give the link.
6. Write a test that fails because of the bug. Show the failure.
7. Fix it where it first goes wrong, not in the UI.
8. Run the full tests. Report the cause, evidence, fix and what is unverified.
