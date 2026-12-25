---
name: ui-check
description: Checks the DNA report UI for layout, safety wording and offline use. Use after changing anything in ui/.
---
Use only the fake report: `.venv/bin/python -m dna_report demo`.

1. Open `out/report.html` at desktop width and at 390px. It is light only, by the owner's choice.
2. Every label and status appears, with text and an icon as well as color.
3. "Not read", "Not on chip" and "Can't interpret" do not look like good news.
4. Low-reliability results show the clinical confirmation warning beside them.
5. The network panel shows no outside requests, and the console has no errors.
6. Long gene and condition names wrap. Nothing scrolls sideways.
7. Keyboard alone reaches every control, and focus is visible.
8. No text says "you have", "all clear" or "no risk".

Report what you saw, with a screenshot, and what you did not check.
