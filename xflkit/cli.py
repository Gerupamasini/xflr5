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


def cmd_polar(a) -> int:
    foil = parse_foil(a.foil)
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
    foil = parse_foil(a.foil)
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
    geo = xfoil.run_geometry(parse_foil(a.foil), a.panels)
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
    if not ok:
        print("run: bash scripts/setup.sh")
    return 0 if ok else 1


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="python3 -m xflkit",
        description="Airfoil analysis with XFoil (the 2D solver used by xflr5), headless.",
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
    p.add_argument("--format", choices=["table", "json", "dat"], default="table")
    p.add_argument("-o", "--output")
    p.set_defaults(func=cmd_foil)

    p = sub.add_parser("check", help="verify that XFoil and Xvfb work")
    p.set_defaults(func=cmd_check)
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except XFoilError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
