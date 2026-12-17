# xflr5 workspace

This repository lets Claude run xflr5-style analyses without the xflr5 GUI.

- `xflkit/xfoil.py` — drives XFoil, the 2D viscous panel solver that xflr5's XDirect module is
  ported from (stdlib only). XFoil runs under a private Xvfb display because it will not start
  without X11.
- `xflkit/vlm.py` — vortex lattice method for wings and planes (numpy), xflr5-style geometry
  (sections with y, chord, offset, dihedral, twist, foil; mirrored surfaces; fin = mirror false;
  hinged `controls`; sideslip and body rates).
- `xflkit/wing.py` — 3D analysis: VLM lift/induced drag + viscous drag interpolated from XFoil
  polars at each strip's (Cl, Re); fixed speed or fixed lift (mass); stability and trim.
  XFoil polars are cached in `~/.cache/xflkit/polars`.
- `xflkit/plot.py` (matplotlib), `xflkit/cli.py` — `python3 -m xflkit {polar,cp,foil,wing,plane,check}`.
- `examples/glider.json` — a complete plane file (wing with dihedral break, elevator, fin).
- `scripts/setup.sh` — installs xfoil, Xvfb, X fonts, numpy and matplotlib, then runs `python3 -m xflkit check`.
- `tests/` — `python3 -m unittest discover -s tests -v` (XFoil tests skip if it is missing).
- `.claude/skills/airfoil-analysis/` (2D) and `.claude/skills/wing-analysis/` (3D) — how to run
  and interpret analyses; read the matching one before answering.

## Conventions

- Run analyses from the repo root: `python3 -m xflkit <polar|cp|foil|wing|plane|check> ...`.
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
- Past stall the Ubuntu XFoil can crash (SIGFPE) or grind for minutes on one point. `run_polar`
  keeps what the polar file already holds, skips the failing point and restarts the branch;
  a watchdog (`POINT_TIMEOUT`) stops a run that stays on one point.
- VLM: control points sit at the parametric mid-point of each strip (semi-circle rule) and
  spanwise spacing is cosine per segment; together they converge at ~20 panels per half. Do not
  revert to geometric mid-points: induced drag would be several percent off at default meshes.
- At the root of a mirrored surface the section "up" vector must be vertical; otherwise camber
  plus dihedral makes the two halves cross (regression test `test_cambered_root_with_dihedral`).
