---
name: airfoil-analysis
description: Run 2D airfoil analyses (lift/drag/moment polars, Cp distributions, thickness and camber) with XFoil, the solver inside xflr5, from this repository's xflkit CLI. Use whenever the user asks about an airfoil or wing section — NACA designations, .dat coordinate files, CL/CD/CM, L/D, stall, Reynolds-number effects, transition, xflr5 or XFoil — including Japanese requests such as 翼型, 揚力係数, 抗力, 揚抗比, 失速, レイノルズ数, 圧力分布.
---

# Airfoil analysis with xflkit

All commands run from the repository root. If `python3 -m xflkit check` fails, run
`bash scripts/setup.sh` first (installs xfoil, Xvfb, fonts, matplotlib).

## Commands

```bash
# Polar: one or more Reynolds numbers, alpha sweep START END STEP (deg)
python3 -m xflkit polar naca2412 --re 2e5 5e5 1e6 --alpha -4 16 0.5 --format json -o out/polar.json --plot out/polar.png

# Sweep CL instead of alpha
python3 -m xflkit polar naca4412 --re 3e5 --cl 0.2 1.2 0.1

# Options: --mach M  --ncrit N (default 9)  --xtr TOP BOT (forced transition, default 1 1)
#          --panels N (repanel)  --iter N (default 100)  --format table|csv|json

# Pressure distribution at one angle
python3 -m xflkit cp naca2412 --re 5e5 --alpha 6 --plot out/cp.png

# Plain flap (control surface): hinge x/c and deflection, + = trailing edge down
python3 -m xflkit polar naca0005 --re 4e4 --alpha -4 4 1 --flap 0.7 5

# Geometry: thickness/camber, or export coordinates
python3 -m xflkit foil naca23012
python3 -m xflkit foil my_foil.dat --format dat -o out/repaneled.dat
```

An airfoil is either NACA digits (`naca2412`, `NACA 23012`, `0012`) or a path to a Selig or
Lednicer `.dat` file. If the user names a non-NACA airfoil (e.g. E387, S1223, Clark Y) and no
file is in the repo, ask them for the coordinates file, or fetch it from a source they approve;
never invent coordinates.

From Python: `from xflkit import parse_foil, run_polar, run_polars, run_cp, run_geometry`.
A flapped foil from Python: `parse_foil("naca0005").with_flap(0.7, 5)` (XFoil GDES FLAP, hinge at
mid-thickness; the polar label gains "flap +5 deg at x/c 0.7"). Below Re ~1e5 compare the change in
Cl with thin-airfoil theory, 2 pi tau delta with tau = 1 - (theta_h - sin theta_h)/pi and
cos theta_h = 1 - 2 x_hinge: XFoil gives only about 0.6 of it at Re 3-8e4, less for upward
deflection of a cambered section, and large deflections often do not converge.
To compare airfoils on one figure, pass polars of several foils to `xflkit.plot.plot_polars`
(at most 8; the legend then names each foil, plus its Re when those differ).

## Workflow

1. Ask (or infer) Reynolds number, Mach and Ncrit if they matter. Typical: model aircraft
   Re 1e5–5e5; small UAV 2e5–1e6; Ncrit 9 for a clean wind tunnel / smooth surface, 5–7 for
   turbulent or rough conditions.
2. Write outputs to `out/` (git-ignored) and prefer `--format json` when you will read the
   numbers back; it includes a `summary` block (CL_max, (L/D)max, CD_min, lift slope,
   zero-lift angle, CM at zero lift).
3. Show plots to the user with SendUserFile when they want to see results.
4. Report the numbers with their conditions (foil, Re, Mach, Ncrit, transition).

## Reading the results honestly

- Non-converged points are dropped. The CLI prints `note: k of n points did not converge`;
  mention gaps near stall instead of hiding them.
- `CL_max_at_range_end: true` means stall was not reached: extend `--alpha` before quoting CL_max.
- XFoil is reliable in attached flow and mild separation. Beyond stall it is not, and it tends to
  over-predict CL_max and under-predict drag slightly. Say so when CL_max or post-stall behaviour
  drives a decision.
- At low Re (< ~2e5) laminar separation bubbles dominate drag and results depend strongly on
  Ncrit; offer a sensitivity run (e.g. Ncrit 5, 9, 12) rather than one answer.
- This is 2D section data. A finite wing has lower lift slope and extra induced drag;
  do not present section CL/CD as whole-aircraft performance.
