"""Headless driver for XFoil, the 2D viscous solver that xflr5's XDirect module is built on.

XFoil is an interactive program: it reads commands on stdin and insists on opening an
X11 window for its plots. On a server it is run here under a private Xvfb display, fed a
command script, and its polar / Cp files are parsed back into Python objects.
"""

from __future__ import annotations

import contextlib
import math
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

XFOIL_BIN = os.environ.get("XFOIL_BIN", "xfoil")


class XFoilError(RuntimeError):
    """XFoil could not be started, or produced no usable output."""


# --------------------------------------------------------------------------- foils


@dataclass(frozen=True)
class Foil:
    """An airfoil: either a NACA 4/5-digit designation or a coordinate (.dat) file."""

    kind: str  # "naca" or "file"
    value: str  # the digits, or an absolute path

    @property
    def label(self) -> str:
        return f"NACA {self.value}" if self.kind == "naca" else os.path.basename(self.value)


def parse_foil(spec: str) -> Foil:
    """Accept 'naca2412', 'NACA 2412', '2412' or a path to a Selig/Lednicer .dat file."""
    s = spec.strip()
    if os.path.isfile(s):
        return Foil("file", os.path.abspath(s))
    m = re.fullmatch(r"(?i)(?:naca[\s:_-]*)?(\d{4,5})", s)
    if m:
        return Foil("naca", m.group(1))
    raise XFoilError(
        f"airfoil not found: {spec!r} (give NACA digits such as 'naca2412', or the path of a .dat file)"
    )


def _is_number_pair(line: str) -> bool:
    parts = line.split()
    if len(parts) < 2:
        return False
    try:
        float(parts[0]), float(parts[1])
        return True
    except ValueError:
        return False


def _stage_foil_file(src: str, workdir: str) -> None:
    """Copy a .dat file into the work dir as foil.dat, adding a name line if it has none.

    XFoil asks interactively for a name when the first line is already a coordinate,
    which would desynchronise the command script.
    """
    with open(src, encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip() for ln in f]
    while lines and not lines[0].strip():
        lines.pop(0)
    if not lines:
        raise XFoilError(f"empty airfoil file: {src}")
    if _is_number_pair(lines[0]):
        lines.insert(0, os.path.splitext(os.path.basename(src))[0])
    with open(os.path.join(workdir, "foil.dat"), "w", encoding="ascii", errors="replace") as f:
        f.write("\n".join(lines) + "\n")


def _load_commands(foil: Foil, panels: int | None) -> list[str]:
    cmds = [f"naca {foil.value}"] if foil.kind == "naca" else ["load foil.dat"]
    if panels:
        # PPAR menu: set the node count, then <return> twice to accept and leave.
        cmds += ["ppar", f"n {int(panels)}", "", ""]
    else:
        cmds += ["pane"]
    return cmds


# --------------------------------------------------------------------------- display


@contextlib.contextmanager
def virtual_display():
    """Yield an environment dict whose DISPLAY points to a private Xvfb server.

    Falls back to an existing DISPLAY when Xvfb is not installed (e.g. on a desktop).
    """
    env = dict(os.environ)
    xvfb = shutil.which("Xvfb")
    if not xvfb:
        if env.get("DISPLAY"):
            yield env
            return
        raise XFoilError("Xvfb is not installed and no DISPLAY is set; run scripts/setup.sh")

    rfd, wfd = os.pipe()
    proc = subprocess.Popen(
        [xvfb, "-displayfd", str(wfd), "-nolisten", "tcp", "-screen", "0", "800x600x24"],
        pass_fds=(wfd,),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    os.close(wfd)
    try:
        with os.fdopen(rfd) as r:
            num = r.readline().strip()  # Xvfb writes the display number once it is ready
        if not num:
            raise XFoilError("Xvfb failed to start")
        env["DISPLAY"] = f":{num}"
        yield env
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()


def _run_xfoil(commands: list[str], workdir: str, env: dict, timeout: float) -> str:
    exe = shutil.which(XFOIL_BIN)
    if not exe:
        raise XFoilError(f"'{XFOIL_BIN}' not found on PATH; run scripts/setup.sh")
    script = "\n".join(commands + ["", "", "quit", ""])
    try:
        proc = subprocess.run(
            [exe],
            input=script,
            capture_output=True,
            text=True,
            cwd=workdir,
            env=env,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as e:
        raise XFoilError(f"XFoil timed out after {timeout:.0f} s") from e
    out = proc.stdout + proc.stderr
    if "Program received signal" in out:
        raise XFoilError("XFoil crashed:\n" + out[-2000:])
    if "designation not implemented" in out:
        raise XFoilError("XFoil does not implement this NACA designation (use 4-digit or 5-digit 210-250 series)")
    if "No airfoil available" in out or "File OPEN error" in out or "File READ error" in out:
        raise XFoilError("XFoil could not load the airfoil; check the .dat file (x y pairs, TE-upper-LE-lower-TE)")
    return out


# --------------------------------------------------------------------------- polars

POLAR_COLUMNS = ("alpha", "CL", "CD", "CDp", "CM", "Top_Xtr", "Bot_Xtr")


@dataclass
class Polar:
    foil: str
    reynolds: float
    mach: float
    ncrit: float
    xtr_top: float
    xtr_bot: float
    rows: list[dict] = field(default_factory=list)  # one dict per converged point
    requested: int = 0  # number of operating points asked for

    @property
    def failed(self) -> int:
        return max(0, self.requested - len(self.rows))

    def summary(self) -> dict:
        return polar_summary(self.rows)

    def to_dict(self) -> dict:
        return {
            "foil": self.foil,
            "reynolds": self.reynolds,
            "mach": self.mach,
            "ncrit": self.ncrit,
            "xtr_top": self.xtr_top,
            "xtr_bot": self.xtr_bot,
            "points_requested": self.requested,
            "points_converged": len(self.rows),
            "summary": self.summary(),
            "rows": self.rows,
        }


def parse_polar_file(text: str) -> tuple[str, list[dict]]:
    """Parse an XFoil polar save file (PACC) into (foil name, rows sorted by alpha)."""
    name = ""
    m = re.search(r"Calculated polar for:\s*(.*)", text)
    if m:
        name = m.group(1).strip()
    lines = text.splitlines()
    header = None
    start = None
    for i, ln in enumerate(lines):
        if ln.strip().startswith("------"):
            header = lines[i - 1].split()
            start = i + 1
            break
    if start is None:
        return name, []
    seen = {}
    for ln in lines[start:]:
        parts = ln.split()
        if len(parts) < len(POLAR_COLUMNS):
            continue
        try:
            vals = [float(p) for p in parts]
        except ValueError:
            continue
        row = {h: v for h, v in zip(header, vals) if h in POLAR_COLUMNS}
        row["CL/CD"] = row["CL"] / row["CD"] if row["CD"] else math.nan
        seen.setdefault(round(row["alpha"], 4), row)  # sweeps restart at 0: keep the first
    return name, [seen[k] for k in sorted(seen)]


def _frange_count(start: float, end: float, step: float) -> int:
    if step == 0 or start == end:
        return 1
    return int(math.floor(abs(end - start) / abs(step) + 1e-9)) + 1


def _sweep_commands(var: str, start: float, end: float, step: float) -> list[str]:
    """Sweep from the value nearest zero outwards, as xflr5 does, for better convergence."""
    cmd_single = "alfa" if var == "alpha" else "cl"
    cmd_seq = "aseq" if var == "alpha" else "cseq"
    step = abs(step) or 1.0
    lo, hi = min(start, end), max(start, end)
    if lo == hi:
        return [f"{cmd_single} {lo:g}"]
    if lo < 0 < hi:
        return [
            f"{cmd_seq} 0 {hi:g} {step:g}",
            "init",  # restart the boundary layer from scratch for the other branch
            f"{cmd_seq} 0 {lo:g} {-step:g}",
        ]
    if lo >= 0:
        return [f"{cmd_seq} {lo:g} {hi:g} {step:g}"]
    return [f"{cmd_seq} {hi:g} {lo:g} {-step:g}"]


def _oper_setup(reynolds: float, mach: float, ncrit: float, xtr_top: float, xtr_bot: float,
                iterations: int) -> list[str]:
    cmds = ["oper"]
    if reynolds > 0:
        cmds += [f"visc {reynolds:g}", "vpar", f"n {ncrit:g}", f"xtr {xtr_top:g} {xtr_bot:g}", ""]
    if mach:
        cmds.append(f"mach {mach:g}")
    cmds.append(f"iter {int(iterations)}")
    return cmds


def run_polar(
    foil: Foil,
    reynolds: float,
    *,
    alpha: tuple[float, float, float] | None = (-4.0, 14.0, 0.5),
    cl: tuple[float, float, float] | None = None,
    mach: float = 0.0,
    ncrit: float = 9.0,
    xtr_top: float = 1.0,
    xtr_bot: float = 1.0,
    panels: int | None = None,
    iterations: int = 100,
    env: dict | None = None,
    timeout: float | None = None,
) -> Polar:
    """Compute one polar (Type 1: fixed Re and Mach). reynolds=0 gives an inviscid polar."""
    var, rng = ("cl", cl) if cl is not None else ("alpha", alpha)
    if rng is None:
        raise XFoilError("give an alpha or a CL range")
    start, end, step = rng
    n = _frange_count(start, end, step)
    with tempfile.TemporaryDirectory(prefix="xfoil_") as wd:
        if foil.kind == "file":
            _stage_foil_file(foil.value, wd)
        cmds = _load_commands(foil, panels)
        cmds += _oper_setup(reynolds, mach, ncrit, xtr_top, xtr_bot, iterations)
        cmds += ["pacc", "polar.txt", ""]
        cmds += _sweep_commands(var, start, end, step)
        cmds += ["pacc"]
        if env is None:
            with virtual_display() as denv:
                out = _run_xfoil(cmds, wd, denv, timeout or 60 + 3 * n)
        else:
            out = _run_xfoil(cmds, wd, env, timeout or 60 + 3 * n)
        ppath = os.path.join(wd, "polar.txt")
        if not os.path.exists(ppath):
            raise XFoilError("XFoil wrote no polar file. Last output:\n" + out[-2000:])
        with open(ppath) as f:
            name, rows = parse_polar_file(f.read())
    if not rows and "Unrecognized" in out:
        raise XFoilError("XFoil did not accept the airfoil or a command:\n" + out[-2000:])
    return Polar(
        foil=name or foil.label,
        reynolds=reynolds,
        mach=mach,
        ncrit=ncrit,
        xtr_top=xtr_top,
        xtr_bot=xtr_bot,
        rows=rows,
        requested=n,
    )


def run_polars(foil: Foil, reynolds_list: list[float], workers: int | None = None, **kw) -> list[Polar]:
    """Run one polar per Reynolds number in parallel, sharing one virtual display."""
    workers = workers or min(len(reynolds_list), os.cpu_count() or 1)
    with virtual_display() as env:
        with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
            futures = [pool.submit(run_polar, foil, re_, env=env, **kw) for re_ in reynolds_list]
            return [f.result() for f in futures]


# --------------------------------------------------------------------------- summary


def _linfit(xs: list[float], ys: list[float]) -> tuple[float, float]:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    return slope, my - slope * mx


def _interp_at_zero(rows: list[dict], key_x: str, key_y: str) -> float | None:
    for a, b in zip(rows, rows[1:]):
        xa, xb = a[key_x], b[key_x]
        if xa == 0:
            return a[key_y]
        if (xa < 0 < xb) or (xb < 0 < xa):
            t = -xa / (xb - xa)
            return a[key_y] + t * (b[key_y] - a[key_y])
    return None


def polar_summary(rows: list[dict]) -> dict:
    """Key figures of a polar. Lift slope is a least-squares fit over -4..+6 deg."""
    if not rows:
        return {}
    clmax = max(rows, key=lambda r: r["CL"])
    cdmin = min(rows, key=lambda r: r["CD"])
    ldmax = max(rows, key=lambda r: r["CL/CD"] if not math.isnan(r["CL/CD"]) else -1e9)
    out = {
        "CL_max": clmax["CL"],
        "alpha_at_CL_max": clmax["alpha"],
        "CD_min": cdmin["CD"],
        "CL_at_CD_min": cdmin["CL"],
        "LD_max": ldmax["CL/CD"],
        "alpha_at_LD_max": ldmax["alpha"],
        "CL_at_LD_max": ldmax["CL"],
        "alpha_range": [rows[0]["alpha"], rows[-1]["alpha"]],
        # True when the highest CL sits on the last converged point: stall was not reached,
        # so the real CL_max may be higher. Extend the sweep before quoting CL_max.
        "CL_max_at_range_end": clmax is rows[-1],
    }
    lin = [r for r in rows if -4.0 <= r["alpha"] <= 6.0]
    if len(lin) >= 3 and len({r["alpha"] for r in lin}) >= 3:
        slope, icpt = _linfit([r["alpha"] for r in lin], [r["CL"] for r in lin])
        out["CL_alpha_per_deg"] = slope
        out["CL_alpha_per_rad"] = slope * 180.0 / math.pi
        out["alpha_zero_lift"] = -icpt / slope if slope else None
    by_cl = sorted(rows, key=lambda r: r["CL"])
    out["CM_at_zero_lift"] = _interp_at_zero(by_cl, "CL", "CM")
    out["CL_at_alpha_0"] = _interp_at_zero(rows, "alpha", "CL")
    return out


# --------------------------------------------------------------------------- Cp and geometry


@dataclass
class CpResult:
    foil: str
    alpha: float
    reynolds: float
    converged: bool
    point: dict | None  # the polar row (CL, CD, CM, transition) when converged
    x: list[float]
    cp: list[float]

    def to_dict(self) -> dict:
        return {
            "foil": self.foil,
            "alpha": self.alpha,
            "reynolds": self.reynolds,
            "converged": self.converged,
            "point": self.point,
            "x": self.x,
            "Cp": self.cp,
        }


def run_cp(
    foil: Foil,
    alpha: float,
    reynolds: float,
    *,
    mach: float = 0.0,
    ncrit: float = 9.0,
    xtr_top: float = 1.0,
    xtr_bot: float = 1.0,
    panels: int | None = None,
    iterations: int = 100,
    step: float = 1.0,
) -> CpResult:
    """Surface Cp at one angle of attack. Viscous runs creep up from 0 deg to help convergence."""
    with tempfile.TemporaryDirectory(prefix="xfoil_") as wd:
        if foil.kind == "file":
            _stage_foil_file(foil.value, wd)
        cmds = _load_commands(foil, panels)
        cmds += _oper_setup(reynolds, mach, ncrit, xtr_top, xtr_bot, iterations)
        cmds += ["pacc", "polar.txt", ""]
        if reynolds > 0 and abs(alpha) > step:
            s = step if alpha > 0 else -step
            cmds.append(f"aseq 0 {alpha - s:g} {s:g}")
        cmds += [f"alfa {alpha:g}", "pacc", "cpwr cp.txt"]
        with virtual_display() as env:
            out = _run_xfoil(cmds, wd, env, 60 + 3 * (abs(alpha) / step + 1))
        cpath = os.path.join(wd, "cp.txt")
        if not os.path.exists(cpath):
            raise XFoilError("XFoil wrote no Cp file. Last output:\n" + out[-2000:])
        xs, cps = [], []
        with open(cpath) as f:
            for ln in f:
                if ln.lstrip().startswith("#"):
                    continue
                parts = ln.split()
                if len(parts) >= 2:
                    xs.append(float(parts[0]))
                    cps.append(float(parts[-1]))
        name, rows = "", []
        ppath = os.path.join(wd, "polar.txt")
        if os.path.exists(ppath):
            with open(ppath) as f:
                name, rows = parse_polar_file(f.read())
    point = next((r for r in rows if abs(r["alpha"] - alpha) < 1e-6), None)
    converged = point is not None or reynolds <= 0
    return CpResult(name or foil.label, alpha, reynolds, converged, point, xs, cps)


@dataclass
class Geometry:
    name: str
    x: list[float]
    y: list[float]
    max_thickness: float | None
    x_max_thickness: float | None
    max_camber: float | None
    x_max_camber: float | None

    def to_dict(self) -> dict:
        return self.__dict__.copy()

    def to_dat(self) -> str:
        return self.name + "\n" + "".join(f"{x:10.6f} {y:10.6f}\n" for x, y in zip(self.x, self.y))


def run_geometry(foil: Foil, panels: int | None = None) -> Geometry:
    """Coordinates (XFoil-panelled, Selig order) plus max thickness and camber."""
    with tempfile.TemporaryDirectory(prefix="xfoil_") as wd:
        if foil.kind == "file":
            _stage_foil_file(foil.value, wd)
        cmds = _load_commands(foil, panels) + ["save out.dat"]
        with virtual_display() as env:
            out = _run_xfoil(cmds, wd, env, 60)
        opath = os.path.join(wd, "out.dat")
        if not os.path.exists(opath):
            raise XFoilError("XFoil could not load the airfoil:\n" + out[-2000:])
        with open(opath) as f:
            lines = f.read().splitlines()
    name = lines[0].strip()
    xs, ys = [], []
    for ln in lines[1:]:
        if _is_number_pair(ln):
            a, b = ln.split()[:2]
            xs.append(float(a))
            ys.append(float(b))

    def grab(pattern):
        hits = re.findall(pattern, out)
        return (float(hits[-1][0]), float(hits[-1][1])) if hits else (None, None)

    t, xt = grab(r"Max thickness\s*=\s*([-\d.Ee+]+)\s+at x =\s*([-\d.Ee+]+)")
    c, xc = grab(r"Max camber\s*=\s*([-\d.Ee+]+)\s+at x =\s*([-\d.Ee+]+)")
    return Geometry(name or foil.label, xs, ys, t, xt, c, xc)
