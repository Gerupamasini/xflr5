"""PNG plots of polars and Cp distributions (matplotlib, optional dependency)."""

from __future__ import annotations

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
    for i, p in enumerate(polars):
        if not p.rows:
            continue
        a = [r["alpha"] for r in p.rows]
        style = dict(color=SERIES[i], linewidth=1.6, marker="o", markersize=3, label=_series_label(p))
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
    if len(polars) == 1:
        sub = f"{_series_label(p0)}, {sub}"
    fig.suptitle(title or f"{p0.foil}  ({sub})", x=0.02, y=0.985, ha="left", fontsize=12)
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
