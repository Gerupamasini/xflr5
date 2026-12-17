---
name: wing-analysis
description: 3D analysis of wings and whole planes (wing + elevator + fin) like xflr5's Miarex — vortex lattice lift, induced drag, viscous drag from XFoil polars, pitching moment, neutral point, static margin, trim, power required and sink rate — with this repository's xflkit CLI. Use whenever the user asks about a wing or an aircraft rather than a 2D section: span, aspect ratio, taper, twist/washout, dihedral, sweep, tail sizing, CG position, stability, glide or power performance, including Japanese requests such as 主翼, 翼幅, アスペクト比, テーパー, ねじり下げ, 上反角, 後退角, 尾翼, 水平尾翼, 重心, 中立点, 静安定, 静安定余裕, トリム, 必要パワー, 沈下率, 滑空比, 鳥人間, 人力飛行機, グライダー.
---

# Wing and plane analysis with xflkit

Run from the repository root. `python3 -m xflkit check` must pass (else `bash scripts/setup.sh`).
For 2D section questions use the airfoil-analysis skill instead.

## Commands

```bash
# Quick straight-tapered wing (sweep = leading-edge sweep, twist = tip twist, negative = washout)
python3 -m xflkit wing --span 1.6 --root-chord 0.25 --tip-chord 0.15 --dihedral 4 --twist -2 \
    --foil naca2412 --speed 12 --plot out/wing.png --span-plot out/wing_span.png

# Whole plane from a JSON file; fixed lift (speed follows from L = m g)
python3 -m xflkit plane examples/glider.json --mass 0.9 --cg 0.085 --alpha -2 12 1 \
    --format json -o out/glider.json --plot out/glider.png --span-plot out/glider_span.png
```

Flight condition, pick one:
- `--speed V` — fixed speed (xflr5 type 1).
- `--mass kg` — fixed lift (xflr5 type 2): adds V, power required, sink rate per alpha.
  The plane file's `mass` is used when neither is given.
- neither — inviscid only (no XFoil runs).

Other options: `--cg X [Z]` (moment reference; enables static margin and trim), `--rho`, `--nu`
(defaults ISA sea level), `--ncrit`, `--ny` (spanwise panels per half surface, default 20),
`--span-alpha` (alpha of the spanwise output), `--inviscid`, `wing --save-plane file.json`
(start a plane file from the quick wing).

## Plane file (JSON)

```json
{"name": "...", "mass": 0.9, "cg": [0.085, 0.0],
 "surfaces": [
  {"name": "wing", "position": [0, 0, 0], "tilt": 1.0, "nx": 8,
   "sections": [
     {"y": 0.0, "chord": 0.22, "offset": 0.0,  "dihedral": 3, "twist": 0,  "foil": "naca2412", "ny": 10},
     {"y": 1.0, "chord": 0.12, "offset": 0.05, "twist": -2, "foil": "airfoils/my.dat"}]},
  {"name": "elevator", "position": [0.8, 0, 0.04], "tilt": -2, "nx": 5, "sections": [...]},
  {"name": "fin", "position": [0.84, 0, 0.04], "mirror": false,
   "sections": [{"y": 0, "chord": 0.13, "dihedral": 90, ...}, {"y": 0.17, "chord": 0.07, ...}]}]}
```

- Units: m, kg, degrees. Axes: x downstream, y to the right, z up.
- `y` is measured along the span from the surface root (unrolled, like xflr5); `offset` is the
  leading-edge x; `dihedral` belongs to the segment outboard of the section; `twist` rotates
  about the section quarter chord (positive nose up); `tilt` rotates the whole surface about
  its root leading edge.
- `mirror: true` (default) reflects the surface about y = 0; a fin is `mirror: false` with
  `dihedral: 90`.
- The first surface is the main wing: it defines reference area (planform), span and MAC,
  unless `"reference": {"area", "span", "chord"}` is given.
- `foil`: NACA digits, a .dat path (relative to the JSON file), or `"flat"` (no camber, no
  viscous drag).
- See `examples/glider.json`. Build the file from the user's numbers; ask for what is missing
  (at least span positions and chords) rather than guessing a geometry.

## Reading the results

- `rows`: per alpha CL, CDi (Trefftz plane), CDv (viscous, from XFoil polars at each strip's
  local CL and Re), CD, L/D, Cm, span efficiency e, and for fixed lift V, power_W, sink_rate.
- `stability`: CL_alpha, Cm_alpha, neutral point x, static margin (fraction of MAC, relative
  to the moment reference), trim alpha / CL / speed where Cm crosses zero.
  Static margin only means something when `--cg` (or `cg` in the file) is the real CG.
  Also lateral-directional static derivatives at the trim alpha (else mid-sweep), from
  sideslip ±2°: `CY_beta_per_rad`, `Cl_beta_per_rad` (dihedral effect, stable < 0),
  `Cn_beta_per_rad` (weathercock, stable > 0). From Python: `VLM(plane).solve(alpha, beta)`
  returns `Cl_roll` and `Cn` (conventional signs, about the reference point).
- `reference.tails`: area, arm (wing MAC c/4 to tail MAC c/4) and volume coefficient of each
  tail surface: Vh = Sh·lh/(S·c), and Vv = Sv·lv/(S·b) for fins (root dihedral ≥ 45°).
  Typical ranges as a sanity check: Vh 0.4–0.7, Vv 0.02–0.05 (models and light aircraft).
- `summary`: (L/D)max, minimum power and sink, `alpha_first_local_stall`.
- `span.strips`: local Cl, Cl_max_2d at the local Re, Cd, Re, induced angle at one alpha.

Honest reporting:
- Lift is linear (VLM): no stall. When a strip's Cl passes its 2D Cl_max the row counts it in
  `stalled_strips` and the summary gives `alpha_first_local_stall`; say that results at and above
  it are not reliable, and that wing CL_max ≈ CL at first local stall (critical-section estimate).
- Stall studies: compare variants at the same speed and static margin (retrim the tail
  incidence for each), and rank them by V_trim / V_first_local_stall, with
  V = sqrt(2mg/(ρ S CL)). Plot `span.strips` Cl / Cl_max_2d at that alpha to see where stall
  begins. Below Re ~7e4, sections of 15% and thicker lose Cl_max quickly as Re falls (H8K
  model, XFoil Ncrit 9: the 16.6% section 1.36 at Re 7.3e4 and 1.17 at 5.6e4, a ~15% blend
  0.98 at 4.3e4), so the small outer chords stall first. Thinning the outer panel then does
  far more than washout, which barely helps until the outer section's Cl_max stops being
  limited by Re.
- Fuselage, interference, propeller and control deflections are not modelled. A fuselage or
  hull moves the neutral point forward and lowers Cn_beta (often a lot for a deep hull); when
  sizing tails, add an empirical estimate (e.g. Raymer: ΔCm_α = K_f W_f² L_f /(c S) per deg,
  Cn_β,fus = −1.3 Vol/(S b)·(D_f/W_f) per rad) and say it is an estimate.
- Sideslip keeps the wake along x (small-beta approximation) and forces act on bound
  vortices only, so an unswept flat wing shows no Cn_beta of its own.
- Tail effectiveness at low Re: the VLM assumes a linear tail lift slope. Below Re ~1e5,
  symmetric sections of 9% and thicker have a dead band near 0° (XFoil: NACA 0009 gives
  0.3–0.5 of the inviscid slope within ±1.5° at Re 2e4–1e5, Ncrit 5 or 9), while thin
  sections keep ~0.8 (NACA 0005). For small models, check the tail polar at its Re and scale
  the tail's share of CL_alpha / Cm_alpha (VLM with tails minus wing alone) by that ratio
  before quoting a neutral point or sizing a tail.
- A fin whose root lies in the plane of a tilted tailplane makes the two lattices cross:
  Cn_beta then swings by tens of percent with millimetre changes. Raise the fin root a few
  mm above the tailplane (or compare ±5 mm) before quoting Cn_beta or sizing a fin.
- Viscous drag is looked up at each strip's local Cl, which already includes the induced angle,
  as xflr5 does; it is a good estimate for attached flow.
- `notes` lists caveats from the run; pass them on.

## Validation (tests/test_vlm.py)

Warren-12 wing: CL_alpha 2.741 vs 2.743, Cm_alpha -3.091 vs -3.10 (reference lifting-surface
values). Elliptic wing e → 1.00. Rectangular AR 6: e 0.982, converged at the default mesh.
NACA 4412 wing zero-lift angle within 0.5° of thin-airfoil theory. Rectangular AR 6 with
5° dihedral: Cl_beta/Γ = −0.73 per rad² (DATCOM about −0.72).
