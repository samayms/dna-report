# DNA Report: agent rules

Shared by Claude Code and Codex. `CLAUDE.md` imports this file, so edit here.

Personal, local-only tool. It runs allelix on an AncestryDNA file, then adds
carrier or at-risk labels, ClinVar stars, chip reliability and a status for each
important variant. It is not a medical device.

## Never touch real DNA data

- Never open, read, search, list, copy, hash or summarize the owner's DNA file or
  any report made from it, even to debug. This includes `private/` and `reports/`.
- Never look for a DNA file elsewhere on this Mac.
- Only the owner runs `analyze` on a real file. Give them the command.
- To debug a real-file problem, ask for the error text without genotypes, then
  reproduce it with a fake file from `dna_report/fake.py`.
- Never paste genotypes into a prompt, commit, log, issue or web request.
- Agents use fake data only. Fake output goes in `out/`.

## Commands

- Check everything: `.venv/bin/python -m pytest`
- Fast tests, no databases: `.venv/bin/python -m pytest -m "not databases"`
- Make the fake file and report: `.venv/bin/python -m dna_report demo`
- Refresh public databases: `.venv/bin/python -m dna_report update`
- Owner only: `.venv/bin/python -m dna_report analyze private/<file>.txt`
- Install: `python3.12 -m venv .venv`, then
  `.venv/bin/pip install --require-hashes -r requirements.lock`

## Definition of done

- The full test command passes, and you show its output.
- A bug fix includes a test that failed before the fix.
- A visible UI change has been looked at in the browser at desktop width and 390px.
- Report what you did not verify. Passing on fake data does not prove that a real
  Ancestry file has the same shape.

## Layout

- `dna_report/cli.py`: commands, and running allelix with the network blocked
- `dna_report/ancestry.py`: small reader for the checked variants only
- `dna_report/labels.py`: carrier, at-risk, stars and reliability rules
- `dna_report/report.py`: joins everything into the JSON the UI reads
- `dna_report/traits.py`, `lineage.py`, `homozygosity.py`, `studies.py`: one report
  section each. They take `Scan.rows` and return plain JSON data
- `dna_report/checked_variants.json`: important variants and their alleles
- `dna_report/fake.py`: fake AncestryDNA file
- `ui/index.html`: UI template. `dna_report/report.py` defines the JSON it reads
- `data/`: downloaded public databases. Not in git.

## Network and privacy

- Only `update` may use the network, and it never takes a DNA file.
- `analyze` passes `--no-update` to allelix and blocks its network access with
  macOS `sandbox-exec`. If that is unavailable it stops. Do not add a bypass.
- The HTML report makes no outside requests: no web fonts, CDNs, analytics or
  remote images. Source links open only when clicked.
- Insert report data into the page as text, never as HTML.
- Reports are written with owner-only permissions (`0600`).

## Result rules

- Never report an unknown as normal. `not_read`, `not_on_chip` and
  `cant_interpret` are different, and none of them is good news.
- Never interpret Ancestry `I` or `D` calls. No published key says what they mean
  at each probe. They are always `cant_interpret`.
- "Normal" means only that this one position shows the usual letters.
- Weak evidence is marked `weak`, never dropped silently or mixed with strong results.
- Say "possible". Never say the owner has a disease, is clear or has no risk.
- Stars measure how well a ClinVar entry was reviewed, not how dangerous it is.
- One copy is "possible carrier" only when the condition is recessive. If a gene
  has both types and the condition does not settle it, use `unclear`, or
  `possible_at_risk` for a gene on the ACMG list.
- One copy of an X-linked variant is `unclear`, or `possible_at_risk` for a gene
  on the ACMG list. ClinGen's `XL` code does not say if one copy is enough.
- Never drop allelix's warnings or its "not checked" lists. If ClinVar was not
  used, stop. A short report must not look like a clean one.
- Two different variants in one recessive gene are `unclear`, not "carrier". A
  chip cannot tell whether they are on the same copy.
- Frequency below 1%, or unknown, is never "higher" reliability. Chips are often
  wrong about rare variants (Weedon et al., BMJ 2021).
- Matching the "alternate" allele is not enough. For Factor V Leiden, the GRCh37
  reference letter is the risk allele.
- Do not estimate ethnicity. Ancestry does it better. Never state the owner's sex.
- The maternal line and long identical stretches are allowed, in their own sections
  only. They never change a health result. Long stretches can come from related
  parents or from a small community, so never name a relationship as fact.
- A trait shows "X in 100 with your result, Y in 100 overall", the group studied and
  the size of the effect. With no published counts, give no percentage.
- A study's listed letter may raise or lower the odds, and may be on the other
  strand. If the match is not certain, say so and claim no direction.
- Take medical facts from ClinVar, ClinGen, CPIC or a cited paper, never memory.

## Allelix

- Pinned to 3.0.1, whose package was compared with its source. Do not edit it.
- To upgrade: read the changelog, compare the new wheel with its git tag, search
  the diff for new network calls, update the lock file with hashes, and run every
  test. Ask the owner first.
- Its JSON schema version is checked at load. A new version must stop the run.

## Git

- Never add AI attribution to commits, PRs or git metadata. No
  "Co-Authored-By" or "Generated with". This applies to Claude and Codex.
- Commit after every finished unit of work, not only at milestones.
- Classify every new file before moving on. Track source, tests and lasting docs.
  Ignore data, reports, logs, caches and personal settings.
- To ignore a file, add the narrowest rule and verify it with
  `git check-ignore -v <path>`. Check `git status --short` before each commit.
- Never commit a DNA file or report, real or fake. Tests generate their own.
- Never push or create a remote without the owner's approval in the current task.

## Delegating work

Default to one agent. Delegate only when the work is independent and the result
can be checked.

- `scout`: broad read-only search. `reviewer`: review of a finished change.
- Keep label rules, privacy code and hard bugs in the main session.
- Give each agent the goal, files, check and what done looks like. Include the
  real-data rule above. It cannot see the conversation.
- Never have two writers on the same file.
- If writing the brief takes longer than making the edit, make the edit.

## Skills

- `wrong-result`: a label, status, star count or genotype looks wrong.
- `ui-check`: after changing `ui/`.

## Stop and ask

- Usage or spend limit reached: stop that item and say so. Do not retry.
- Before using any new data source, dependency or network call.
- Before anything that would send, sync or publish a report.
