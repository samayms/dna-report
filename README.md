# DNA Report

A private, local-only tool. It reads an AncestryDNA file and writes a plain-language
report. It compares the whole file with public databases stored on your Mac (ClinVar,
ClinGen, gnomAD, ClinPGx and the GWAS Catalog), and gives a clear status for 27
important positions. It is not a medical test.

## Setup

Needs Python 3.12 and about 11 GB of disk space. Only `update` uses the internet, and it never reads a DNA file.

```bash
python3.12 -m venv .venv
```

```bash
.venv/bin/pip install --require-hashes -r requirements.lock
```

```bash
.venv/bin/python -m dna_report update
```

## Try it with fake data

```bash
.venv/bin/python -m dna_report demo
```

Writes a fake file and a report from it to `out/report.html`.

## Run it on your own file

Put your file (a `.txt`, or a `.zip` holding one) in `private/`, then run:

```bash
.venv/bin/python -m dna_report analyze private/<file>.txt
```

The report lands in a new folder in `reports/`. Network access is blocked
during this (macOS `sandbox-exec`); if that fails, the tool stops.

A full-size file takes a few minutes.

## What is in the report

- **Health and medicines**: known variants in your file. Weak evidence is kept apart.
- **Traits**: eight traits, with "X in 100 with your result, Y in 100 overall" where a study published it.
- **DNA story**: your mother's line on the PhyloTree, and long stretches where both copies match.
- **Studies**: a searchable list of published links. These are weak, and say little about one person.

It leaves out ethnicity and relatives, which Ancestry covers.

## What the labels mean

- **Possible at risk**: a variant linked to a condition, in a number of copies that may matter.
- **Possible carrier**: one copy of a variant, for a condition that usually needs two.
- **Unclear**: the databases or inheritance pattern do not settle it.
- **Drug response**: may affect how a medicine works. Do not change medicine because of it.
- **Study link**: found in large group studies, which says little about one person.

Checked positions show one status:

- **Found**: the variant letter was reported.
- **Normal at this spot**: only the usual letters, for that one position.
- **Not read** or **Not on chip**: unknown.
- **Can't interpret**: a code the tool does not decode.

ClinVar stars (0 to 4) show review quality, not how dangerous a variant is.

## Limits

- Chips are often wrong about rare variants. Confirm serious results with a clinical lab test.
- Insertions and deletions are never interpreted.
- "Normal at this spot" covers one position. Nothing found is not all clear.

## Replacing the report design

The report is built from `ui/index.html`. A new design must keep exactly one
`<head>` tag and one `<script>` tag with `id="report-data"`, or the tool stops
with an error. Run `demo` to check it.

## Privacy and credits

This repository holds code only. DNA files, reports and downloaded databases are
ignored by Git. Never commit or attach them to an issue.

Analysis is done by [allelix](https://github.com/allelix/allelix) (AGPL-3.0), which is
installed separately. The maternal tree is PhyloTree Build 17, in the format made for
[Haplogrep](https://github.com/genepi/phylotree-rcrs-17). Community notes come from
[SNPedia](https://www.snpedia.com/) (CC BY-NC-SA 3.0 US). None of their data is in this repository.
