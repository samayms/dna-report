---
name: ui-check
description: Checks the DNA report UI for layout, safety wording and offline use. Use after changing anything in ui/.
---
Use only the fake report: `.venv/bin/python -m dna_report demo`.

1. Open `out/report.html` at desktop width and at 390px, in light and dark mode.
2. The "Fake test data" banner is visible on every screen.
3. Every label and status appears, with text and an icon as well as color.
4. "Not read", "Not on chip" and "Can't interpret" do not look like good news.
5. Low-reliability results show the clinical confirmation warning beside them.
6. The network panel shows no outside requests, and the console has no errors.
7. Long gene and condition names wrap. Nothing scrolls sideways.
8. Keyboard alone reaches every control, and focus is visible.
9. No text says "you have", "all clear" or "no risk".

Report what you saw, with a screenshot, and what you did not check.
