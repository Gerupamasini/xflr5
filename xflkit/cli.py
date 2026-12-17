"""Command line: python3 -m xflkit {polar,cp,foil,check} ..."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import shutil
import sys

from . import xfoil
from .xfoil import XFoilError, parse_foil


def _floats(text: str) -> list[float]:
    return [float(t) for t in text.replace(",", " ").split()]


def _add_flow_args(p: argparse.ArgumentParser, multi_re: bool) -> None:
    if multi_re:
        p.add_argument("--re", required=True, nargs="+", action="extend", metavar="RE",
                       help="Reynolds number(s), e.g. --re 2e5 5e5 1e6 (comma or space separated); 0 = inviscid")
    else:
        p.add_argument("--re", required=True, type=float, help="Reynolds number; 0 = inviscid")
    p.add_argument("--mach", type=float, default=0.0, help="Mach number (default 0)")
    p.add_argument("--ncrit", type=float, default=9.0, help="e^N transition criterion (default 9)")
    p.add_argument("--xtr", type=float, nargs=2, default=[1.0, 1.0], metavar=("TOP", "BOT"),
                   help="forced transition x/c on top and bottom (default 1 1 = free transition)")
    p.add_argument("--panels", type=int, default=None, help="repanel with this many nodes (default: XFoil's 160)")
    p.add_argument("--iter", type=int, default=100, help="max viscous iterations per point (default 100)")
    _add_flap_arg(p)


def _add_flap_arg(p: argparse.ArgumentParser) -> None:
    p.add_argument("--flap", type=float, nargs=2, metavar=("HINGE", "DEG"),
                   help="deflect a plain flap: hinge x/c and angle in degrees (+ = trailing edge down)")


def _fmt(v) -> str:
    if v is None:
        return "-"
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        return f"{v:.5g}"
    return str(v)


def _polar_table(p: xfoil.Polar) -> str:
    cols = ["alpha", "CL", "CD", "CDp", "CM", "CL/CD", "Top_Xtr", "Bot_Xtr"]
    out = io.StringIO()
    re_txt = f"Re={p.reynolds:,.0f}" if p.reynolds > 0 else "inviscid"
    out.write(f"# {p.foil}  {re_txt}  M={p.mach:g}  Ncrit={p.ncrit:g}  xtr={p.xtr_top:g}/{p.xtr_bot:g}  "
              f"converged {len(p.rows)}/{p.requested}\n")
    out.write("".join(f"{c:>10}" for c in cols) + "\n")
    for r in p.rows:
        out.write("".join(f"{r.get(c, float('nan')):>10.4f}" if c != "CD" and c != "CDp"
                          else f"{r[c]:>10.5f}" for c in cols) + "\n")
    s = p.summary()
    if s:
        out.write("# summary: " + ", ".join(f"{k}={_fmt(v)}" for k, v in s.items() if k != "alpha_range") + "\n")
    return out.getvalue()


def _polar_csv(polars: list[xfoil.Polar]) -> str:
    out = io.StringIO()
    cols = ["foil", "Re", "Mach", "Ncrit", "alpha", "CL", "CD", "CDp", "CM", "CL/CD", "Top_Xtr", "Bot_Xtr"]
    w = csv.writer(out)
    w.writerow(cols)
    for p in polars:
        for r in p.rows:
            w.writerow([p.foil, p.reynolds, p.mach, p.ncrit] + [r.get(c) for c in cols[4:]])
    return out.getvalue()


def _emit(text: str, path: str | None) -> None:
    if path:
        with open(path, "w") as f:
            f.write(text)
        print(f"wrote {path}", file=sys.stderr)
    else:
        sys.stdout.write(text)


def _foil_arg(a):
    foil = parse_foil(a.foil)
    if getattr(a, "flap", None):
        foil = foil.with_flap(*a.flap)
    return foil


def cmd_polar(a) -> int:
    foil = _foil_arg(a)
    reynolds = [v for tok in a.re for v in _floats(tok)]
    alpha = tuple(a.alpha) if a.cl is None else None
    cl = tuple(a.cl) if a.cl is not None else None
    polars = xfoil.run_polars(
        foil, reynolds, alpha=alpha, cl=cl, mach=a.mach, ncrit=a.ncrit, xtr_top=a.xtr[0], xtr_bot=a.xtr[1],
        panels=a.panels, iterations=a.iter,
    )
    if a.format == "json":
        _emit(json.dumps([p.to_dict() for p in polars], indent=1) + "\n", a.output)
    elif a.format == "csv":
        _emit(_polar_csv(polars), a.output)
    else:
        _emit("\n".join(_polar_table(p) for p in polars), a.output)
    for p in polars:
        if p.failed:
            print(f"note: {p.failed} of {p.requested} points did not converge at Re={p.reynolds:g}",
                  file=sys.stderr)
    if a.plot:
        from .plot import plot_polars

        print(f"wrote {plot_polars(polars, a.plot)}", file=sys.stderr)
    return 0 if any(p.rows for p in polars) else 2


def cmd_cp(a) -> int:
    foil = _foil_arg(a)
    res = xfoil.run_cp(foil, a.alpha, a.re, mach=a.mach, ncrit=a.ncrit, xtr_top=a.xtr[0], xtr_bot=a.xtr[1],
                       panels=a.panels, iterations=a.iter)
    if a.format == "json":
        _emit(json.dumps(res.to_dict(), indent=1) + "\n", a.output)
    else:
        out = io.StringIO()
        if a.format == "table":
            out.write(f"# {res.foil} alpha={res.alpha:g} Re={res.reynolds:g} converged={res.converged}\n")
            if res.point:
                out.write("# " + ", ".join(f"{k}={_fmt(v)}" for k, v in res.point.items()) + "\n")
        w = csv.writer(out)
        w.writerow(["x", "Cp"])
        for x, c in zip(res.x, res.cp):
            w.writerow([x, c])
        _emit(out.getvalue(), a.output)
    if not res.converged:
        print("warning: XFoil did not converge at this angle; Cp is from an unconverged solution",
              file=sys.stderr)
    if a.plot:
        from .plot import plot_cp

        geo = xfoil.run_geometry(foil, a.panels)
        print(f"wrote {plot_cp(res, a.plot, geo)}", file=sys.stderr)
    return 0 if res.converged else 3


def cmd_foil(a) -> int:
    geo = xfoil.run_geometry(_foil_arg(a), a.panels)
    if a.format == "dat":
        _emit(geo.to_dat(), a.output)
    elif a.format == "json":
        _emit(json.dumps(geo.to_dict(), indent=1) + "\n", a.output)
    else:
        _emit(
            f"name: {geo.name}\npoints: {len(geo.x)}\n"
            f"max thickness: {_fmt(geo.max_thickness)} at x/c = {_fmt(geo.x_max_thickness)}\n"
            f"max camber: {_fmt(geo.max_camber)} at x/c = {_fmt(geo.x_max_camber)}\n",
            a.output,
        )
    return 0


def cmd_check(a) -> int:
    ok = True
    for name in (xfoil.XFOIL_BIN, "Xvfb"):
        path = shutil.which(name)
        print(f"{name:8s} {'OK  ' + path if path else 'MISSING'}")
        ok &= bool(path)
    try:
        import numpy  # noqa: F401

        print("numpy    OK (wing / plane analysis enabled)")
    except ImportError:
        print("numpy    MISSING (wing / plane analysis disabled)")
        ok = False
    try:
        import matplotlib  # noqa: F401

        print("matplotlib OK (plots enabled)")
    except ImportError:
        print("matplotlib missing (plots disabled)")
    if ok:
        try:
            p = xfoil.run_polar(parse_foil("0012"), 1e6, alpha=(0, 2, 2))
            print(f"xfoil run OK: NACA 0012 Re=1e6 alpha=2 -> CL={p.rows[-1]['CL']:.4f}")
        except XFoilError as e:
            print(f"xfoil run FAILED: {e}")
            ok = False
    if ok:
        from .vlm import VLM, simple_wing

        r = VLM(simple_wing(6.0, 1.0)).solve(4.0)
        print(f"vlm run OK: rectangular AR 6 wing alpha=4 -> CL={r.CL:.4f}")
    if not ok:
        print("run: bash scripts/setup.sh")
    return 0 if ok else 1


# --------------------------------------------------------------------------- 3D


def _plane_table(r: dict) -> str:
    out = io.StringIO()
    c, rf, st = r["conditions"], r["reference"], r["stability"]
    if r["analysis"] == "fixed_lift":
        kind = f"fixed lift, m = {c['mass']:g} kg"
    elif r["analysis"] == "fixed_speed":
        kind = f"fixed speed, V = {c['speed']:g} m/s"
    else:
        kind = "inviscid"
    out.write(f"# {r['plane']}: {kind}; rho = {c['rho']:g} kg/m3, nu = {c['nu']:.4g} m2/s, Ncrit = {c['ncrit']:g}\n")
    out.write(f"# S = {rf['area']:.4g} m2, b = {rf['span']:.4g} m, AR = {rf['aspect_ratio']:.3g}, "
              f"MAC = {rf['mac']:.4g} m (LE at x = {rf['mac_le_x']:.4g} m), {rf['panels']} panels\n")
    cols = [("alpha", "alpha", "{:8.2f}"), ("CL", "CL", "{:8.4f}"), ("CDi", "CDi", "{:9.5f}"),
            ("CDv", "CDv", "{:9.5f}"), ("CD", "CD", "{:9.5f}"), ("L/D", "LD", "{:7.2f}"), ("Cm", "Cm", "{:8.4f}"),
            ("e", "e", "{:6.3f}")]
    if r["analysis"] == "fixed_lift":
        cols += [("V", "V", "{:7.2f}"), ("P[W]", "power_W", "{:8.2f}"), ("sink", "sink_rate", "{:6.3f}")]
    if r["analysis"] != "inviscid":
        cols += [("stall", "stalled_strips", "{:5d}")]
    widths = [len(f.format(1)) if "d" not in f else 5 for _, _, f in cols]
    out.write("".join(f"{h:>{w}}" for (h, _, _), w in zip(cols, widths)) + "\n")
    for row in r["rows"]:
        cells = []
        for (_, k, f), w in zip(cols, widths):
            v = row.get(k)
            cells.append(f.format(v) if v is not None else f"{'-':>{w}}")
        out.write("".join(cells) + "\n")
    ref = "CG" if st.get("reference_is_cg") else "1/4 MAC"
    parts = [f"moment reference x = {st['moment_reference_x']:.4g} m ({ref})"]
    if st.get("CL_alpha_per_rad") is not None:
        parts.append(f"CL_alpha = {st['CL_alpha_per_rad']:.3f}/rad, Cm_alpha = {st['Cm_alpha_per_rad']:.3f}/rad")
    if st.get("neutral_point_x") is not None:
        parts.append(f"neutral point x = {st['neutral_point_x']:.4g} m, static margin = {100 * st['static_margin']:.1f}% MAC")
    if st.get("alpha_trim") is not None:
        t = f"trim alpha = {st['alpha_trim']:.2f} deg, CL = {st['CL_trim']:.3f}"
        if st.get("V_trim"):
            t += f", V = {st['V_trim']:.2f} m/s"
        parts.append(t)
    out.write("# stability: " + "; ".join(parts) + "\n")
    if st.get("Cn_beta_per_rad") is not None:
        out.write(f"# lateral (alpha = {st['lateral_alpha']:.2f} deg): CY_beta = {st['CY_beta_per_rad']:.4f}, "
                  f"Cl_beta = {st['Cl_beta_per_rad']:.4f}, Cn_beta = {st['Cn_beta_per_rad']:.4f} /rad "
                  "(stable: Cl_beta < 0, Cn_beta > 0)\n")
    sa = st.get("stability_axes")
    if sa:
        out.write(f"# rates (stability axes, per rad of pb/2V, qc/2V, rb/2V): Cl_p = {sa['Cl_p']:.4f}, "
                  f"Cn_p = {sa['Cn_p']:.4f}, Cl_r = {sa['Cl_r']:.4f}, Cn_r = {sa['Cn_r']:.4f}, Cm_q = {sa['Cm_q']:.3f}; "
                  f"Cl_beta = {sa['Cl_beta']:.4f}, Cn_beta = {sa['Cn_beta']:.4f}\n")
    if st.get("deflections_deg"):
        out.write("# deflections: " + ", ".join(f"{k} = {v:g} deg" for k, v in st["deflections_deg"].items()) + "\n")
    for name, d in (st.get("controls") or {}).items():
        out.write(f"# control '{name}' (per rad; positive = TE down, fin TE right; Cl, Cn in stability axes): CL_d = {d['CL_delta']:.4f}, "
                  f"Cm_d = {d['Cm_delta']:.4f}, CY_d = {d['CY_delta']:.4f}, Cl_d = {d['Cl_delta']:.4f}, "
                  f"Cn_d = {d['Cn_delta']:.4f}\n")
    for t in rf.get("tails", []):
        sym = "Vv" if t["kind"] == "vertical" else "Vh"
        out.write(f"# tail '{t['surface']}': S = {t['area']:.4g} m2, arm = {t['arm']:.4g} m, {sym} = {t['volume']:.3f}\n")
    if r["summary"]:
        out.write("# summary: " + ", ".join(f"{k}={_fmt(v)}" for k, v in r["summary"].items()) + "\n")
    for n in r["notes"]:
        out.write(f"# note: {n}\n")
    return out.getvalue()


def _run_3d(a, plane) -> int:
    from .wing import Conditions, analyze

    if a.mass is not None:
        plane.mass = a.mass
    if a.cg is not None:
        plane.cg = (a.cg[0], a.cg[1] if len(a.cg) > 1 else 0.0)
    if a.speed is not None and a.mass is not None:
        raise ValueError("give either --speed (fixed speed) or --mass (fixed lift), not both")
    mass = plane.mass if a.speed is None else None
    cond = Conditions(speed=a.speed, mass=mass, rho=a.rho, nu=a.nu, ncrit=a.ncrit, viscous=not a.inviscid)
    start, end, step = a.alpha
    n = int(math.floor(abs(end - start) / abs(step) + 1e-9)) + 1
    alphas = [start + i * abs(step) * (1 if end >= start else -1) for i in range(n)]
    deflections = {}
    for item in a.deflect or []:
        name, sep, deg = item.partition("=")
        if not sep:
            raise ValueError(f"--deflect expects NAME=DEG, got '{item}'")
        deflections[name.strip()] = float(deg)
    res = analyze(plane, alphas, cond, ny=a.ny, span_alpha=a.span_alpha,
                  log=lambda m: print(m, file=sys.stderr), deflections=deflections)
    if a.format == "json":
        _emit(json.dumps(res, indent=1) + "\n", a.output)
    else:
        _emit(_plane_table(res), a.output)
    if a.plot:
        from .plot import plot_plane_polars

        print(f"wrote {plot_plane_polars(res, a.plot)}", file=sys.stderr)
    if a.span_plot:
        from .plot import plot_span

        print(f"wrote {plot_span(res, plane, a.span_plot, a.ny)}", file=sys.stderr)
    return 0


def cmd_wing(a) -> int:
    from .vlm import plane_to_dict, simple_wing

    plane = simple_wing(a.span, a.root_chord, a.tip_chord, sweep=a.sweep, dihedral=a.dihedral, twist=a.twist,
                        foil=a.foil, tip_foil=a.tip_foil, nx=a.nx, ny=a.ny, name=a.name)
    if a.save_plane:
        if a.mass is not None:
            plane.mass = a.mass
        if a.cg is not None:
            plane.cg = (a.cg[0], a.cg[1] if len(a.cg) > 1 else 0.0)
        with open(a.save_plane, "w") as f:
            json.dump(plane_to_dict(plane), f, indent=2)
        print(f"wrote {a.save_plane}", file=sys.stderr)
    return _run_3d(a, plane)


def cmd_plane(a) -> int:
    from .vlm import load_plane

    return _run_3d(a, load_plane(a.file))


def _add_3d_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--alpha", type=float, nargs=3, default=[-4.0, 12.0, 1.0], metavar=("START", "END", "STEP"),
                   help="angle-of-attack sweep in degrees (default -4 12 1)")
    p.add_argument("--speed", type=float, help="fixed-speed analysis at this airspeed (m/s)")
    p.add_argument("--mass", type=float, help="fixed-lift analysis for this mass (kg): speed follows from L = mg")
    p.add_argument("--cg", type=float, nargs="+", metavar="X [Z]", help="centre of gravity x [z] (m): moment "
                   "reference, static margin and trim")
    p.add_argument("--rho", type=float, default=1.225, help="air density kg/m3 (default 1.225)")
    p.add_argument("--nu", type=float, default=1.461e-5, help="kinematic viscosity m2/s (default 1.461e-5)")
    p.add_argument("--ncrit", type=float, default=9.0, help="Ncrit of the XFoil polars (default 9)")
    p.add_argument("--inviscid", action="store_true", help="skip viscous drag (no XFoil runs)")
    p.add_argument("--ny", type=int, default=20, help="spanwise panels per half surface when sections set none (default 20)")
    p.add_argument("--span-alpha", type=float, help="alpha for the spanwise output (default: trim, else best L/D)")
    p.add_argument("--deflect", action="append", metavar="NAME=DEG",
                   help="deflect a control defined in the plane file (repeatable; positive = trailing edge down, "
                        "fin trailing edge right; ailerons: right trailing edge down)")
    p.add_argument("--format", choices=["table", "json"], default="table")
    p.add_argument("-o", "--output")
    p.add_argument("--plot", metavar="PNG", help="save polar plots (CL, drag polar, L/D, Cm, power, sink)")
    p.add_argument("--span-plot", metavar="PNG", help="save spanwise Cl / loading plot with top and front views")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="python3 -m xflkit",
        description="xflr5-style analysis, headless: airfoils with XFoil (polar, cp, foil) and "
                    "wings / planes with a vortex lattice method plus XFoil viscous drag (wing, plane).",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("polar", help="lift/drag/moment polar over a range of alpha or CL")
    p.add_argument("foil", help="NACA digits (naca2412) or a .dat coordinate file")
    _add_flow_args(p, multi_re=True)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--alpha", type=float, nargs=3, default=[-4.0, 14.0, 0.5], metavar=("START", "END", "STEP"),
                   help="angle-of-attack sweep in degrees (default -4 14 0.5)")
    g.add_argument("--cl", type=float, nargs=3, metavar=("START", "END", "STEP"), help="sweep CL instead of alpha")
    p.add_argument("--format", choices=["table", "csv", "json"], default="table")
    p.add_argument("-o", "--output", help="write to this file instead of stdout")
    p.add_argument("--plot", metavar="PNG", help="also save a 4-panel polar plot")
    p.set_defaults(func=cmd_polar)

    p = sub.add_parser("cp", help="pressure distribution at one angle of attack")
    p.add_argument("foil")
    p.add_argument("--alpha", type=float, required=True, help="angle of attack in degrees")
    _add_flow_args(p, multi_re=False)
    p.add_argument("--format", choices=["table", "csv", "json"], default="table")
    p.add_argument("-o", "--output")
    p.add_argument("--plot", metavar="PNG", help="also save a Cp plot")
    p.set_defaults(func=cmd_cp)

    p = sub.add_parser("foil", help="airfoil geometry: thickness, camber, coordinates")
    p.add_argument("foil")
    p.add_argument("--panels", type=int, default=None)
    _add_flap_arg(p)
    p.add_argument("--format", choices=["table", "json", "dat"], default="table")
    p.add_argument("-o", "--output")
    p.set_defaults(func=cmd_foil)

    p = sub.add_parser("wing", help="3D analysis (VLM + XFoil polars) of a straight-tapered wing")
    p.add_argument("--span", type=float, required=True, help="tip-to-tip span (m)")
    p.add_argument("--root-chord", type=float, required=True, help="root chord (m)")
    p.add_argument("--tip-chord", type=float, help="tip chord (m; default = root chord)")
    p.add_argument("--sweep", type=float, default=0.0, help="leading-edge sweep (deg)")
    p.add_argument("--dihedral", type=float, default=0.0, help="dihedral (deg)")
    p.add_argument("--twist", type=float, default=0.0, help="tip twist (deg, negative = washout)")
    p.add_argument("--foil", default="flat", help="root airfoil: NACA digits, .dat file or 'flat'")
    p.add_argument("--tip-foil", help="tip airfoil (default: same as root)")
    p.add_argument("--nx", type=int, default=8, help="chordwise panels (default 8)")
    p.add_argument("--name", default="wing")
    p.add_argument("--save-plane", metavar="JSON", help="also write the wing as a plane file for later editing")
    _add_3d_args(p)
    p.set_defaults(func=cmd_wing)

    p = sub.add_parser("plane", help="3D analysis of a plane described in a JSON file (wing, elevator, fin...)")
    p.add_argument("file", help="plane definition (.json); see examples/glider.json")
    _add_3d_args(p)
    p.set_defaults(func=cmd_plane)

    p = sub.add_parser("check", help="verify that XFoil and Xvfb work")
    p.set_defaults(func=cmd_check)
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (XFoilError, ValueError, FileNotFoundError, json.JSONDecodeError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
