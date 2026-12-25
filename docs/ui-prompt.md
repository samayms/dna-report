# UI brief for Claude Design

```text
Design a private, local-only web app called "DNA Report". It shows one person's
AncestryDNA results in plain language. It runs offline on their own computer.

AUDIENCE
A curious adult with no genetics background. They may be anxious. The design must
be calm, honest and easy to scan. Never alarming, never falsely reassuring.

SCREENS (desktop and 390px phone width, light only, no dark mode or theme picker)
1. Overview: counts by result type, the few findings that matter most, how much of
   the file could be read, and database dates.
2. Findings: searchable list. Filter by label, stars and reliability. Sort by
   importance or gene.
3. Finding detail: what was found, what it may mean, copies carried (1 or 2),
   inheritance, ClinVar stars, how common it is, how far to trust the chip
   reading, and what to do next.
4. Checked variants: a table of important variants, each with one status.
5. What could not be checked: counts, notices, and a long list of positions
   (possibly thousands). Link to it from the overview. Never show it as good news.
6. About and limits: sources, versions, and what this test cannot tell you.

LABELS (color plus icon plus text, never color alone)
- possible_at_risk: "Possible at risk"
- possible_carrier: "Possible carrier"
- unclear: "Unclear"
- drug_response: "Drug response"
- trait: "Trait"

CHECKED-VARIANT STATUSES (must look clearly different from each other)
- found: "Found"
- normal: "Normal at this spot"
- not_read: "Not read"
- not_on_chip: "Not on chip"
- cant_interpret: "Can't interpret"
Only "normal" may look like a good result. The last three mean "we don't know".

RULES
- Show ClinVar review as 0 to 4 stars with its text. Explain that stars measure
  how well reviewed the evidence is, not how dangerous the variant is.
- When reliability is "low", put this next to the result: "DNA chips are often
  wrong about rare variants. Confirm with a clinical lab test."
- Never say "you have" a disease, "all clear" or "no risk".
- No uploads, accounts, analytics, share buttons, web fonts, CDNs or remote images.
- Meet WCAG AA. Support keyboard use and printing.
- Design empty, loading, error and very long list states (5,000 findings).

DATA (the app reads one JSON object in this shape; any field may be null)
{
  "schema_version": 1,
  "is_synthetic": true,
  "generated_at": "2026-12-25T12:00:00Z",
  "input": { "format": "ancestrydna", "build": "GRCh37",
             "total": 677000, "not_read": 4200, "indel_calls": 900 },
  "sources": [ { "name": "ClinVar", "version": "2026-12-21", "used": true } ],
  "findings": [ {
    "id": "rs1800562-A", "rsid": "rs1800562", "gene": "HFE",
    "chromosome": "6", "position": 26093141,
    "condition": "Hemochromatosis type 1", "details": [], "genotype": "AG", "copies": 1,
    "inheritance": ["AR"], "label": "possible_carrier",
    "label_reason": "One copy found. This condition usually needs two.",
    "source": "ClinVar", "significance": "Pathogenic", "stars": 2,
    "review_status": "criteria provided, multiple submitters, no conflicts",
    "population_frequency": 0.0126, "reliability": "higher",
    "reliability_reason": "Common enough for chips to read well.",
    "url": "https://www.ncbi.nlm.nih.gov/clinvar/variation/9/"
  } ],
  "notices": [ { "code": "di_calls_not_checked", "count": 900,
    "message": "Insertion/deletion results could not be checked." } ],
  "not_checked": [ { "rsid": "rs80357906", "gene": "BRCA1", "name": "5382insC",
    "reason": "di_call", "message": "Not checked. This is not a normal result." } ],
  "checked_variants": [ {
    "rsid": "rs113993960", "gene": "CFTR", "name": "F508del",
    "status": "cant_interpret", "genotype": "DI",
    "explanation": "The chip reported an insertion/deletion code we can't decode."
  } ]
}
details is a list of longer notes, used mostly by drug_response findings (often 10
to 30 entries, so collapse them). reliability is "higher", "low" or "unknown". inheritance codes: AR = needs two
copies, AD = one copy can be enough, XL = X-linked, SD = semidominant,
MT = mitochondrial, UD = undetermined.

DELIVERABLE
Plain HTML, CSS and JavaScript with no build step and no external requests. Load
data from an inline <script type="application/json" id="report-data"> tag. Insert
all data as text, never as HTML. Use invented sample data covering every label and
status.
```
