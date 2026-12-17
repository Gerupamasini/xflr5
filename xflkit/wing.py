"""3D analysis of wings and planes: VLM lift and induced drag plus viscous drag interpolated
from XFoil polars at each strip's local CL and Reynolds number, as xflr5's Miarex does.

Two kinds of analysis, matching xflr5's polar types:
  fixed speed (type 1): give speed; Re of every strip is fixed.
  fixed lift  (type 2): give mass; at each alpha the speed is the one that makes L = m g.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from dataclasses import dataclass

import numpy as np

from . import xfoil
from .vlm import VLM, Plane, control_names, tail_volumes

G = 9.80665
RHO_SL = 1.225  # kg/m^3, ISA sea level
NU_SL = 1.461e-5  # m^2/s, ISA sea level
POLAR_ALPHA = (-10.0, 20.0, 0.5)
CACHE_VERSION = 1


# --------------------------------------------------------------------------- polar mesh


@dataclass
class _ReTable:
    re: float
    cl: np.ndarray  # increasing, attached-flow branch from CL_min to CL_max
    cd: np.ndarray
    clmax: float
    clmin: float


class FoilPolars:
    """XFoil polars of one airfoil at several Reynolds numbers, interpolated in (CL, log Re)."""

    def __init__(self, foil: str, polars: list[dict]):
        self.foil = foil
        tables = []
        for p in polars:
            rows = sorted(p["rows"], key=lambda r: r["alpha"])
            if len(rows) < 5:
                continue
            cl = np.array([r["CL"] for r in rows])
            cd = np.array([r["CD"] for r in rows])
            imax = int(np.argmax(cl))
            imin = int(np.argmin(cl[: imax + 1]))
            seg_cl = np.maximum.accumulate(cl[imin : imax + 1])
            seg_cd = cd[imin : imax + 1]
            keep = np.concatenate([[True], np.diff(seg_cl) > 1e-6])
            tables.append(_ReTable(p["reynolds"], seg_cl[keep], seg_cd[keep], float(cl[imax]), float(cl[imin])))
        if not tables:
            raise xfoil.XFoilError(f"XFoil produced no usable polar for {foil}")
        self.tables = sorted(tables, key=lambda t: t.re)
        self.logre = np.log([t.re for t in self.tables])

    def _bracket(self, re: float):
        lr = math.log(max(re, 1.0))
        if len(self.tables) == 1 or lr <= self.logre[0]:
            return self.tables[0], self.tables[0], 0.0, lr < self.logre[0] - 1e-9
        if lr >= self.logre[-1]:
            return self.tables[-1], self.tables[-1], 0.0, lr > self.logre[-1] + 1e-9
        i = int(np.searchsorted(self.logre, lr)) - 1
        w = (lr - self.logre[i]) / (self.logre[i + 1] - self.logre[i])
        return self.tables[i], self.tables[i + 1], float(w), False

    def at(self, cl: float, re: float) -> tuple[float, float, bool]:
        """(Cd, local CL_max, outside) at a lift coefficient and Reynolds number.

        outside is True when cl is beyond the attached-flow range of the polars (stall)
        or re is outside the computed Reynolds range; Cd is then clamped.
        """
        lo, hi, w, re_out = self._bracket(re)
        cd = (1 - w) * np.interp(cl, lo.cl, lo.cd) + w * np.interp(cl, hi.cl, hi.cd)
        clmax = (1 - w) * lo.clmax + w * hi.clmax
        clmin = (1 - w) * lo.clmin + w * hi.clmin
        return float(cd), float(clmax), bool(re_out or cl > clmax or cl < clmin)


def _cache_dir() -> str:
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "xflkit", "polars")


def _cache_key(foil: str, re: float, ncrit: float) -> str:
    h = hashlib.sha1()
    if os.path.isfile(foil):
        with open(foil, "rb") as f:
            h.update(f.read())
    else:
        h.update(foil.encode())
    h.update(json.dumps([re, ncrit, POLAR_ALPHA, CACHE_VERSION]).encode())
    return h.hexdigest()[:20]


def reynolds_grid(re_min: float, re_max: float) -> list[float]:
    """Reynolds numbers covering [re_min, re_max] from a fixed ladder of 5 per decade
    (1.0, 1.6, 2.5, 4.0, 6.3 x 10^n), so cached polars are reused between analyses."""
    lo = math.floor(5 * math.log10(max(re_min, 1e3)) + 1e-9)
    hi = math.ceil(5 * math.log10(max(re_max, re_min, 1e3)) - 1e-9)
    out = []
    for k in range(lo, max(hi, lo + 1) + 1):
        v = 10 ** (k / 5)
        mag = 10 ** math.floor(math.log10(v) - 1)
        out.append(float(round(v / mag) * mag))
    return out


def polar_mesh(foils: list[str], re_list: list[float], ncrit: float = 9.0, use_cache: bool = True,
               log=None) -> dict[str, FoilPolars]:
    """Run (or load from cache) XFoil polars for every foil at every Reynolds number."""
    cdir = _cache_dir()
    out = {}
    for foil in foils:
        have, todo = [], []
        for re in re_list:
            path = os.path.join(cdir, _cache_key(foil, re, ncrit) + ".json")
            if use_cache and os.path.exists(path):
                with open(path) as f:
                    have.append(json.load(f))
            else:
                todo.append((re, path))
        if todo:
            if log:
                log(f"XFoil: {os.path.basename(foil)} at Re = " + ", ".join(f"{r:.3g}" for r, _ in todo))
            polars = xfoil.run_polars(xfoil.parse_foil(foil), [r for r, _ in todo], alpha=POLAR_ALPHA, ncrit=ncrit)
            os.makedirs(cdir, exist_ok=True)
            for (re, path), p in zip(todo, polars):
                d = {"reynolds": re, "ncrit": ncrit, "rows": p.rows}
                with open(path, "w") as f:
                    json.dump(d, f)
                have.append(d)
        out[foil] = FoilPolars(foil, have)
    return out


# --------------------------------------------------------------------------- analysis


@dataclass
class Conditions:
    speed: float | None = None  # m/s, fixed-speed analysis
    mass: float | None = None  # kg, fixed-lift analysis
    rho: float = RHO_SL
    nu: float = NU_SL
    ncrit: float = 9.0
    viscous: bool = True

    @property
    def kind(self) -> str:
        if self.mass:
            return "fixed_lift"
        if self.speed:
            return "fixed_speed"
        return "inviscid"


def _f(x):
    """JSON-friendly float (None for nan / None)."""
    if x is None:
        return None
    x = float(x)
    return None if math.isnan(x) or math.isinf(x) else x


def _linfit(x, y):
    x, y = np.asarray(x), np.asarray(y)
    A = np.vstack([x, np.ones_like(x)]).T
    (m, c), *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(m), float(c)


def _crossing(xs, ys):
    """First x where y crosses zero (linear interpolation), or None."""
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if y0 == 0:
            return x0
        if y0 * y1 < 0:
            return x0 + (x1 - x0) * (-y0) / (y1 - y0)
    return None


def _f_dict(d: dict) -> dict:
    return {k: _f(v) for k, v in d.items()}


def _dynamic_derivatives(vlm: VLM, alpha: float, rp, rm, db: float) -> dict:
    """Sideslip, rate and pitch-rate derivatives per radian in stability axes (inviscid).

    Rates are non-dimensional: p b/2V, q c/2V, r b/2V. Roll and yaw moments and rates are about
    the stability axes, the ones for lateral control and handling qualities.
    """
    h = 0.02
    pp, pm = vlm.solve(alpha, p=h, stability_axes=True), vlm.solve(alpha, p=-h, stability_axes=True)
    rr, rl = vlm.solve(alpha, r=h, stability_axes=True), vlm.solve(alpha, r=-h, stability_axes=True)
    qp, qm = vlm.solve(alpha, q=h), vlm.solve(alpha, q=-h)
    return {
        "Cl_beta": (rp.Cl_roll_s - rm.Cl_roll_s) / db, "Cn_beta": (rp.Cn_s - rm.Cn_s) / db,
        "Cl_p": (pp.Cl_roll_s - pm.Cl_roll_s) / (2 * h), "Cn_p": (pp.Cn_s - pm.Cn_s) / (2 * h),
        "CY_p": (pp.CY - pm.CY) / (2 * h),
        "Cl_r": (rr.Cl_roll_s - rl.Cl_roll_s) / (2 * h), "Cn_r": (rr.Cn_s - rl.Cn_s) / (2 * h),
        "CY_r": (rr.CY - rl.CY) / (2 * h),
        "CL_q": (qp.CL - qm.CL) / (2 * h), "Cm_q": (qp.Cm - qm.Cm) / (2 * h),
    }


def analyze(plane: Plane, alphas, cond: Conditions, ny: int = 20, ref_point=None,
            span_alpha: float | None = None, log=None, deflections: dict | None = None) -> dict:
    """Sweep alpha and return a JSON-ready result: rows, stability, summary and spanwise data.

    deflections: {control name: deg} applied throughout (e.g. an elevator setting to trim).
    """
    deflections = dict(deflections or {})
    vlm = VLM(plane, ny=ny, ref_point=ref_point, deflections=deflections)
    lat = vlm.lat
    S, b, c = plane.S, plane.b, plane.c
    AR = b * b / S
    alphas = [float(a) for a in alphas]
    sols = [vlm.solve(a) for a in alphas]

    def speed_for(CL):
        if cond.mass:
            return math.sqrt(2 * cond.mass * G / (cond.rho * S * CL)) if CL > 0.02 else None
        return cond.speed

    speeds = [speed_for(r.CL) for r in sols]
    viscous = cond.viscous and any(v for v in speeds)
    foils = sorted({f for mix in lat.strip_foils for f in mix if f != "flat"})
    notes = []
    mesh = {}
    if viscous and foils:
        res = [v * ch / cond.nu for v in speeds if v for ch in lat.strip_chord]
        re_min, re_max = min(res), min(max(res), 1e7)
        if max(res) > 1e7:
            notes.append("some points exceed Re 1e7; their viscous drag uses the Re = 1e7 polar")
        mesh = polar_mesh(foils, reynolds_grid(re_min, re_max), cond.ncrit, log=log)
    if viscous and any(f == "flat" for mix in lat.strip_foils for f in mix):
        notes.append("'flat' sections carry no viscous drag")
    if not cond.viscous:
        notes.append("viscous drag skipped on request (inviscid run): CD is induced drag only")
    elif not viscous:
        notes.append("inviscid: give a speed or a mass for viscous drag")
    if cond.mass and any(v is None for v in speeds):
        notes.append("fixed lift: rows with CL <= 0.02 have no level-flight speed and are left without drag")

    def strips_viscous(sol, V):
        n = len(lat.strip_y)
        cd = np.zeros(n)
        clmax = np.full(n, np.nan)
        outside = np.zeros(n, bool)
        re = lat.strip_chord * V / cond.nu
        for i, mix in enumerate(lat.strip_foils):
            cmax = 0.0
            wsum = 0.0
            for f, w in mix.items():
                if f == "flat" or f not in mesh:
                    continue
                d, cm, out = mesh[f].at(float(sol.strip_cl[i]), float(re[i]))
                cd[i] += w * d
                cmax += w * cm
                wsum += w
                outside[i] |= out
            if wsum:
                clmax[i] = cmax / wsum
        return cd, clmax, outside, re

    rows = []
    main_mask = lat.strip_surface == 0
    for a, sol, V in zip(alphas, sols, speeds):
        row = {"alpha": a, "CL": sol.CL, "CDi": sol.CDi, "Cm": sol.Cm,
               # span efficiency is meaningless near zero lift
               "e": sol.CL ** 2 / (math.pi * AR * sol.CDi) if abs(sol.CL) > 0.1 and sol.CDi > 1e-9 else None}
        if V is not None:
            row["V"] = V
        if viscous and V is not None and mesh:
            cd, clmax, outside, re = strips_viscous(sol, V)
            CDv = float(np.sum(cd * lat.strip_chord * lat.strip_width)) / S
            CD = sol.CDi + CDv
            stalled = int(np.sum(sol.strip_cl[main_mask] > clmax[main_mask]))
            q = 0.5 * cond.rho * V * V
            row.update(
                CDv=CDv, CD=CD, LD=sol.CL / CD, Re_min=float(re.min()), Re_max=float(re.max()),
                drag_N=q * S * CD, power_W=q * S * CD * V,
                stalled_strips=stalled, outside_polar=int(outside.sum()),
            )
            if cond.mass:
                row["sink_rate"] = V * CD / sol.CL
        elif cond.mass and V is None:
            row["CD"] = row["LD"] = None  # no level flight at this alpha (CL too small)
        else:
            row["CD"] = sol.CDi
            row["LD"] = sol.CL / sol.CDi if sol.CDi > 1e-9 else None
        rows.append(row)

    # stability: linear fits of the inviscid coefficients
    rad = [math.radians(a) for a in alphas]
    stab = {"moment_reference_x": float(vlm.ref[0]), "moment_reference_z": float(vlm.ref[2]),
            "reference_is_cg": plane.cg is not None and ref_point is None}
    if len(alphas) >= 2:
        cla, _ = _linfit(rad, [r.CL for r in sols])
        cma, _ = _linfit(rad, [r.Cm for r in sols])
        x_np = float(vlm.ref[0]) - (cma / cla) * c if cla else None
        stab.update(CL_alpha_per_rad=cla, Cm_alpha_per_rad=cma, neutral_point_x=x_np,
                    static_margin=(x_np - float(vlm.ref[0])) / c if x_np is not None else None)
        a_trim = _crossing(alphas, [r.Cm for r in sols])
        if a_trim is not None:
            st = vlm.solve(a_trim)
            stab.update(alpha_trim=a_trim, CL_trim=st.CL)
            v_trim = speed_for(st.CL)
            if v_trim and cond.mass:
                stab["V_trim"] = v_trim
        # lateral-directional static derivatives (inviscid), at trim or mid-sweep, beta = +-2 deg
        a_lat = stab.get("alpha_trim", alphas[len(alphas) // 2])
        rp, rm = vlm.solve(a_lat, 2.0), vlm.solve(a_lat, -2.0)
        db = math.radians(4.0)
        stab.update(lateral_alpha=a_lat, CY_beta_per_rad=(rp.CY - rm.CY) / db,
                    Cl_beta_per_rad=(rp.Cl_roll - rm.Cl_roll) / db, Cn_beta_per_rad=(rp.Cn - rm.Cn) / db)
        stab["stability_axes"] = _f_dict(_dynamic_derivatives(vlm, a_lat, rp, rm, db))
        ctl = {}
        for name in control_names(plane):
            d0 = deflections.get(name, 0.0)
            hi = vlm.deflected({**deflections, name: d0 + 2.0}).solve(a_lat)
            lo = vlm.deflected({**deflections, name: d0 - 2.0}).solve(a_lat)
            dd = math.radians(4.0)
            ctl[name] = _f_dict({"CL_delta": (hi.CL - lo.CL) / dd, "Cm_delta": (hi.Cm - lo.Cm) / dd,
                                 "CY_delta": (hi.CY - lo.CY) / dd, "Cl_delta": (hi.Cl_roll_s - lo.Cl_roll_s) / dd,
                                 "Cn_delta": (hi.Cn_s - lo.Cn_s) / dd})
        if ctl:
            stab["controls"] = ctl
        if deflections:
            stab["deflections_deg"] = deflections

    # summary
    summ = {}
    ok = [r for r in rows if r.get("LD") is not None and r.get("CD") is not None]
    if ok:
        best = max(ok, key=lambda r: r["LD"])
        summ.update(LD_max=best["LD"], alpha_at_LD_max=best["alpha"], CL_at_LD_max=best["CL"])
        if "V" in best:
            summ["V_at_LD_max"] = best["V"]
    pw = [r for r in rows if r.get("power_W") is not None]
    if pw and cond.mass:
        mp = min(pw, key=lambda r: r["power_W"])
        summ.update(power_min_W=mp["power_W"], V_at_power_min=mp["V"], alpha_at_power_min=mp["alpha"],
                    sink_min=mp["sink_rate"])
        ms = min(pw, key=lambda r: r["V"])
        summ["V_min_in_sweep"] = ms["V"]
    first = next((r for r in rows if r.get("stalled_strips")), None)
    if first is not None:
        summ.update(alpha_first_local_stall=first["alpha"], CL_at_first_local_stall=first["CL"])
        notes.append("some main-surface strips exceed their 2D CL_max within the sweep: "
                     "results at and above alpha_first_local_stall are not reliable")

    # spanwise distribution
    if span_alpha is None:
        span_alpha = stab.get("alpha_trim") if plane.cg is not None and "alpha_trim" in stab else None
    if span_alpha is None:
        span_alpha = summ.get("alpha_at_LD_max", alphas[len(alphas) // 2])
    sol = vlm.solve(span_alpha)
    V = speed_for(sol.CL)
    span = {"alpha": span_alpha, "CL": sol.CL, "V": V, "strips": []}
    if viscous and V and mesh:
        cd, clmax, outside, re = strips_viscous(sol, V)
    else:
        cd = clmax = re = None
    names = [s.name for s in plane.surfaces]
    for i in np.lexsort((lat.strip_y, lat.strip_surface)):
        st = {"surface": names[lat.strip_surface[i]], "y": lat.strip_y[i], "z": lat.strip_z[i],
              "x_c4": lat.strip_x[i], "chord": lat.strip_chord[i], "width": lat.strip_width[i],
              "Cl": sol.strip_cl[i],
              "induced_angle_deg": sol.strip_ai[i]}
        if cd is not None:
            st.update(Cd=cd[i], Re=re[i], Cl_max_2d=clmax[i])
        span["strips"].append({k: _f(v) if not isinstance(v, str) else v for k, v in st.items()})

    mac, xle = plane.main.mac
    return {
        "plane": plane.name,
        "analysis": cond.kind,
        "conditions": {"speed": cond.speed, "mass": cond.mass, "rho": cond.rho, "nu": cond.nu,
                       "ncrit": cond.ncrit},
        "reference": {"area": S, "span": b, "chord": c, "aspect_ratio": AR,
                      "mac": mac, "mac_le_x": xle + plane.main.position[0], "panels": lat.n,
                      "tails": [{k: _f(v) if isinstance(v, float) else v for k, v in t.items()}
                                for t in tail_volumes(plane)]},
        "rows": [{k: v if isinstance(v, int) else _f(v) for k, v in r.items()} for r in rows],
        "stability": {k: _f(v) if isinstance(v, float) else v for k, v in stab.items()},
        "summary": {k: _f(v) for k, v in summ.items()},
        "span": span,
        "notes": notes,
    }
