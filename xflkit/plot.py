"""PNG plots of polars, Cp distributions and wing analyses (matplotlib, optional dependency)."""

from __future__ import annotations

import math

import numpy as np

# Categorical slots in fixed order (one per Reynolds number / series), light surface.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"


def _mpl():
    try:
        import matplotlib
    except ImportError as e:  # pragma: no cover
        raise RuntimeError("matplotlib is not installed: python3 -m pip install matplotlib") from e
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.size": 9,
            "text.color": TEXT,
            "axes.labelcolor": TEXT,
            "axes.edgecolor": TEXT_2,
            "axes.linewidth": 0.6,
            "xtick.color": TEXT_2,
            "ytick.color": TEXT_2,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
        }
    )
    return plt


def _series_label(p) -> str:
    lab = f"Re = {p.reynolds:,.0f}" if p.reynolds > 0 else "inviscid"
    if p.mach:
        lab += f", M = {p.mach:g}"
    return lab


def plot_polars(polars, path: str, title: str | None = None) -> str:
    """2x2 panel: CL-alpha, CL-CD, CL/CD-alpha, CM-alpha. One colour per polar."""
    plt = _mpl()
    if len(polars) > len(SERIES):
        raise ValueError(f"at most {len(SERIES)} polars per plot; split them into several figures")
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), dpi=150)
    (ax_cl, ax_dp), (ax_ld, ax_cm) = axes
    # Comparing airfoils: name each series by its foil (and its Re when those differ too).
    several_foils = len({p.foil for p in polars}) > 1
    one_flow = len({(p.reynolds, p.mach) for p in polars}) == 1

    def label(p):
        if not several_foils:
            return _series_label(p)
        return p.foil if one_flow else f"{p.foil}, {_series_label(p)}"

    for i, p in enumerate(polars):
        if not p.rows:
            continue
        a = [r["alpha"] for r in p.rows]
        style = dict(color=SERIES[i], linewidth=1.6, marker="o", markersize=3, label=label(p))
        ax_cl.plot(a, [r["CL"] for r in p.rows], **style)
        ax_dp.plot([r["CD"] for r in p.rows], [r["CL"] for r in p.rows], **style)
        ax_ld.plot(a, [r["CL/CD"] for r in p.rows], **style)
        ax_cm.plot(a, [r["CM"] for r in p.rows], **style)
    for ax, xl, yl, ttl in (
        (ax_cl, "α (deg)", "CL", "Lift"),
        (ax_dp, "CD", "CL", "Drag polar"),
        (ax_ld, "α (deg)", "CL / CD", "Lift-to-drag ratio"),
        (ax_cm, "α (deg)", "CM (c/4)", "Pitching moment"),
    ):
        ax.set(xlabel=xl, ylabel=yl)
        ax.set_title(ttl, loc="left", fontsize=10)
        ax.axhline(0, color=TEXT_2, linewidth=0.6)
    if len(polars) > 1:
        ax_cl.legend(loc="lower right")
    p0 = polars[0]
    sub = f"Ncrit = {p0.ncrit:g}, xtr = {p0.xtr_top:g}/{p0.xtr_bot:g}"
    if len(polars) == 1 or (several_foils and one_flow):
        sub = f"{_series_label(p0)}, {sub}"
    head = "Airfoil comparison" if several_foils else p0.foil
    fig.suptitle(title or f"{head}  ({sub})", x=0.02, y=0.985, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_cp(result, path: str, geometry=None) -> str:
    """Cp along the chord, plotted with -Cp up (suction on top) as is customary."""
    plt = _mpl()
    if geometry is not None:
        fig, (ax, axg) = plt.subplots(
            2, 1, figsize=(8, 6), dpi=150, gridspec_kw={"height_ratios": [4, 1]}, sharex=True
        )
    else:
        fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
        axg = None
    ax.plot(result.x, result.cp, color=SERIES[0], linewidth=1.6)
    ax.invert_yaxis()
    ax.axhline(0, color=TEXT_2, linewidth=0.6)
    ax.set(ylabel="Cp (negative up)")
    head = f"{result.foil}  α = {result.alpha:g}°"
    head += f", Re = {result.reynolds:,.0f}" if result.reynolds > 0 else ", inviscid"
    if result.point:
        head += f"   CL = {result.point['CL']:.3f}, CD = {result.point['CD']:.5f}, CM = {result.point['CM']:.4f}"
    if not result.converged:
        head += "   (NOT CONVERGED)"
    ax.set_title(head, loc="left", fontsize=10)
    if axg is not None:
        axg.plot(geometry.x, geometry.y, color=TEXT, linewidth=1.0)
        axg.set_aspect("equal", adjustable="datalim")
        axg.set(xlabel="x / c")
        axg.grid(False)
    else:
        ax.set(xlabel="x / c")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------- 3D (wing / plane)


def _xy(rows, kx, ky):
    pts = [(r[kx], r[ky]) for r in rows if r.get(kx) is not None and r.get(ky) is not None]
    return [p[0] for p in pts], [p[1] for p in pts]


def plot_plane_polars(result: dict, path: str) -> str:
    """CL-alpha, drag polar, L/D, Cm (+ power and sink rate against speed for fixed-lift runs)."""
    plt = _mpl()
    rows = result["rows"]
    fixed_lift = result["analysis"] == "fixed_lift"
    ncol = 3 if fixed_lift else 2
    fig, axes = plt.subplots(2, ncol, figsize=(4.6 * ncol, 7.5), dpi=150)
    axes = axes.flatten()
    style = dict(linewidth=1.6, marker="o", markersize=3)
    ax = axes[0]
    ax.plot(*_xy(rows, "alpha", "CL"), color=SERIES[0], **style)
    ax.set(xlabel="α (deg)", ylabel="CL")
    ax.set_title("Lift", loc="left", fontsize=10)
    ax = axes[1]
    has_visc = any(r.get("CDv") is not None for r in rows)
    if has_visc:
        x, y = _xy(rows, "CD", "CL")
        ax.plot(x, y, color=SERIES[0], label="total CD", **style)
    x, y = _xy(rows, "CDi", "CL")
    ax.plot(x, y, color=SERIES[1], label="induced CDi", **style)
    ax.set(xlabel="CD", ylabel="CL")
    ax.set_title("Drag polar", loc="left", fontsize=10)
    if has_visc:
        ax.legend(loc="lower right")
    ax = axes[2] if fixed_lift else axes[2]
    ax.plot(*_xy(rows, "alpha", "LD"), color=SERIES[0], **style)
    ax.set(xlabel="α (deg)", ylabel="CL / CD")
    ax.set_title("Lift-to-drag ratio" + ("" if has_visc else " (inviscid)"), loc="left", fontsize=10)
    ax = axes[3]
    ax.plot(*_xy(rows, "alpha", "Cm"), color=SERIES[0], **style)
    st = result["stability"]
    if st.get("alpha_trim") is not None:
        ax.plot([st["alpha_trim"]], [0.0], marker="D", color=TEXT, markersize=6, linestyle="none")
        ax.annotate(f"trim {st['alpha_trim']:.1f}°", (st["alpha_trim"], 0.0), textcoords="offset points",
                    xytext=(6, 6), fontsize=8, color=TEXT)
    ref = "CG" if st.get("reference_is_cg") else "¼ MAC"
    ax.set(xlabel="α (deg)", ylabel=f"Cm (about {ref})")
    ax.set_title("Pitching moment", loc="left", fontsize=10)
    if fixed_lift:
        ax = axes[4]
        ax.plot(*_xy(rows, "V", "power_W"), color=SERIES[0], **style)
        ax.set(xlabel="V (m/s)", ylabel="power required (W)")
        ax.set_title("Power required", loc="left", fontsize=10)
        ax = axes[5]
        ax.plot(*_xy(rows, "V", "sink_rate"), color=SERIES[0], **style)
        ax.set(xlabel="V (m/s)", ylabel="sink rate (m/s)")
        ax.invert_yaxis()
        ax.set_title("Glide sink rate", loc="left", fontsize=10)
    for a in axes:
        a.axhline(0, color=TEXT_2, linewidth=0.6)
    c = result["conditions"]
    if fixed_lift:
        cond = f"fixed lift, m = {c['mass']:g} kg"
    elif result["analysis"] == "fixed_speed":
        cond = f"fixed speed, V = {c['speed']:g} m/s"
    else:
        cond = "inviscid"
    rf = result["reference"]
    fig.suptitle(f"{result['plane']}  ({cond}; S = {rf['area']:.3g} m², b = {rf['span']:.3g} m, "
                 f"AR = {rf['aspect_ratio']:.3g})", x=0.02, y=0.985, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_span(result: dict, plane, path: str, ny: int = 20) -> str:
    """Spanwise Cl (with the local 2D CL_max), load against elliptic, and top/front views."""
    from .vlm import build_lattice

    plt = _mpl()
    lat = build_lattice(plane, ny)
    span = result["span"]
    names = [s.name for s in plane.surfaces]
    fig = plt.figure(figsize=(10, 9.5), dpi=150)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.1, 1.0, 1.0])
    ax1 = fig.add_subplot(gs[0, :])
    ax2 = fig.add_subplot(gs[1, :], sharex=ax1)
    ax_top = fig.add_subplot(gs[2, 0])
    ax_front = fig.add_subplot(gs[2, 1])

    plotted = 0
    for si, name in enumerate(names):
        st = [s for s in span["strips"] if s["surface"] == name]
        if plane.surfaces[si].mirror is False or not st or plotted >= len(SERIES):
            continue  # a fin carries no lift in symmetric flight
        ys = [s["y"] for s in st]
        ax1.plot(ys, [s["Cl"] for s in st], color=SERIES[plotted], linewidth=1.6, label=f"{name} Cl")
        if si == 0 and st[0].get("Cl_max_2d") is not None:
            ax1.plot(ys, [s["Cl_max_2d"] for s in st], color=SERIES[plotted], linewidth=1.0, linestyle="--",
                     label=f"{name} 2D CL_max at local Re")
        plotted += 1
    ax1.set(ylabel="local Cl")
    ax1.set_title(f"Spanwise lift, α = {span['alpha']:.2f}°, CL = {span['CL']:.3f}"
                  + (f", V = {span['V']:.2f} m/s" if span.get("V") else ""), loc="left", fontsize=10)
    ax1.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=7)
    ax1.axhline(0, color=TEXT_2, linewidth=0.6)

    main = [s for s in span["strips"] if s["surface"] == names[0]]
    cref = result["reference"]["chord"]
    ys = np.array([s["y"] for s in main])
    load = np.array([s["Cl"] * s["chord"] for s in main])
    widths = np.array([s["width"] for s in main])
    half_b = float(np.max(np.abs(np.concatenate([lat.strip_pa[lat.strip_surface == 0, 1],
                                                 lat.strip_pb[lat.strip_surface == 0, 1]]))))
    lift = float(np.sum(load * widths))  # integral of c*Cl over the span
    ell = 4 * lift / (math.pi * 2 * half_b) * np.sqrt(np.clip(1 - (ys / half_b) ** 2, 0, None))
    ax2.plot(ys, load / cref, color=SERIES[0], linewidth=1.6, label=f"{names[0]} c·Cl / c_ref")
    ax2.plot(ys, ell / cref, color=TEXT_2, linewidth=1.0, linestyle="--", label="elliptic, same lift")
    ax2.set(xlabel="y (m)", ylabel="c·Cl / c_ref")
    ax2.set_title("Span loading", loc="left", fontsize=10)
    ax2.legend(loc="lower center", ncol=2, fontsize=8)

    for si in range(len(plane.surfaces)):
        col = SERIES[si % len(SERIES)]
        for o in lat.strip_outline[lat.strip_surface == si]:
            loop = np.vstack([o, o[:1]])
            ax_top.plot(loop[:, 1], loop[:, 0], color=col, linewidth=0.5)
            ax_front.plot(loop[:, 1], loop[:, 2], color=col, linewidth=0.8)
    st = result["stability"]
    if st.get("neutral_point_x") is not None:
        ax_top.plot([0], [st["neutral_point_x"]], marker="^", color=TEXT, linestyle="none", label="neutral point")
    ax_top.plot([0], [st["moment_reference_x"]], marker="o", color=TEXT, markerfacecolor="white",
                linestyle="none", label="CG" if st.get("reference_is_cg") else "moment ref.")
    ax_top.invert_yaxis()
    ax_top.set_aspect("equal", adjustable="datalim")
    ax_top.set(xlabel="y (m)", ylabel="x (m)")
    ax_top.set_title("Top view", loc="left", fontsize=10)
    ax_top.legend(loc="lower right", fontsize=7)
    ax_front.set_aspect("equal", adjustable="datalim")
    ax_front.set(xlabel="y (m)", ylabel="z (m)")
    ax_front.set_title("Front view", loc="left", fontsize=10)
    fig.suptitle(result["plane"], x=0.02, y=0.99, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)
    return path
