# xflr5 workspace

This repository lets Claude run xflr5-style airfoil analyses without the xflr5 GUI.

- `xflkit/` — Python CLI and library (stdlib only; matplotlib optional for plots) that drives
  XFoil, the 2D viscous panel solver that xflr5's XDirect module is ported from. XFoil runs under a
  private Xvfb display because it will not start without X11.
- `scripts/setup.sh` — installs xfoil, Xvfb, X fonts and matplotlib, then runs `python3 -m xflkit check`.
- `tests/` — `python3 -m unittest discover -s tests -v` (solver tests skip if XFoil is missing).
- `.claude/skills/airfoil-analysis/` — how to run and interpret analyses; read it before answering
  any airfoil question.

## Conventions

- Run analyses from the repo root: `python3 -m xflkit <polar|cp|foil|check> ...`.
- Put generated files in `out/` (git-ignored); do not commit results unless asked.
- Airfoil coordinate files the user supplies go in `airfoils/`.
- The user writes in Japanese; answer in Japanese unless asked otherwise, keeping symbols
  (CL, CD, Re, α) as is.

## Gotchas

- Never send XFoil's `plop` / `g` (disable graphics) command: the Ubuntu build crashes with
  SIGFPE after it. xflkit uses Xvfb instead.
- XFoil's prompts are positional; an unexpected prompt desynchronises the script. `_stage_foil_file`
  adds a name line to bare coordinate files for this reason.
- XFoil truncates long file names, so all runs happen in a temp dir with short names.
