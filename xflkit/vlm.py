"""Vortex lattice method for wings and planes, in the spirit of xflr5's Miarex VLM.

Geometry follows xflr5's wing table: each surface is a list of sections giving the position
along the (unrolled) span, chord, leading-edge offset, dihedral of the next segment, twist and
airfoil. Mirrored surfaces (wings, elevators) are reflected about y = 0; a fin is a surface with
mirror = false and dihedral 90.

Axes: x downstream, y to starboard (right), z up. Angles in degrees at the interface.
Each panel carries a horseshoe vortex: bound segment on the panel quarter-chord line, trailing
legs parallel to +x. The flow tangency condition is applied at the three-quarter-chord point on
the camber surface. Forces come from Kutta-Joukowski on the bound segments (with the local induced
velocity), induced drag from a Trefftz-plane integration.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, field

import numpy as np

FOUR_PI = 4.0 * math.pi


# --------------------------------------------------------------------------- definition


@dataclass
class Section:
    y: float  # position along the unrolled span from the surface root, m
    chord: float
    offset: float = 0.0  # x of the leading edge relative to the surface origin, m
    dihedral: float = 0.0  # deg, of the segment outboard of this section
    twist: float = 0.0  # deg, nose-up positive, about the section quarter chord
    foil: str = "flat"  # NACA designation, .dat path, or "flat"
    ny: int | None = None  # spanwise panels in the segment outboard of this section


@dataclass
class Control:
    """A hinged trailing-edge surface (aileron, elevator, rudder, flap).

    Positive deflection moves the trailing edge toward the surface's lower side: down on a wing
    or tailplane, and to the right (+y) on a fin with dihedral 90, whose upper side faces left.
    On a mirrored surface the mirror half deflects the same way when symmetric (elevator, flap)
    and the opposite way when not (aileron: positive = right trailing edge down).
    """
    name: str
    y0: float  # span position (unrolled, from the surface root, like Section.y) of the inner end, m
    y1: float  # outer end, m
    hinge: float = 0.75  # hinge line as a fraction of the local chord
    symmetric: bool = True


@dataclass
class Surface:
    name: str
    sections: list[Section]
    position: tuple[float, float, float] = (0.0, 0.0, 0.0)
    tilt: float = 0.0  # deg, nose-up, about the root leading edge
    mirror: bool = True
    nx: int = 8  # chordwise panels
    controls: list[Control] = field(default_factory=list)

    @property
    def span(self) -> float:
        """Unrolled span (both halves when mirrored)."""
        s = self.sections[-1].y - self.sections[0].y
        return 2 * (s + self.sections[0].y) if self.mirror else s

    @property
    def area(self) -> float:
        """Planform area (unrolled), both halves when mirrored."""
        a = sum(
            0.5 * (s0.chord + s1.chord) * (s1.y - s0.y) for s0, s1 in zip(self.sections, self.sections[1:])
        )
        return 2 * a if self.mirror else a

    @property
    def mac(self) -> tuple[float, float]:
        """Mean aerodynamic chord and the x of its leading edge (surface coordinates)."""
        num_c = num_x = 0.0
        for s0, s1 in zip(self.sections, self.sections[1:]):
            dy = s1.y - s0.y
            if dy <= 0:
                continue
            # exact integrals of c^2 and c*x_le for linear c(y), x_le(y)
            c0, c1, x0, x1 = s0.chord, s1.chord, s0.offset, s1.offset
            num_c += dy * (c0 * c0 + c0 * c1 + c1 * c1) / 3.0
            num_x += dy * (2 * c0 * x0 + c0 * x1 + c1 * x0 + 2 * c1 * x1) / 6.0
        half_area = self.area / (2 if self.mirror else 1)
        return num_c / half_area, num_x / half_area


@dataclass
class Plane:
    name: str
    surfaces: list[Surface]
    mass: float | None = None  # kg
    cg: tuple[float, float] | None = None  # (x, z) of the centre of gravity, m
    ref_area: float | None = None
    ref_span: float | None = None
    ref_chord: float | None = None
    base_dir: str = "."  # where relative airfoil paths are resolved

    @property
    def main(self) -> Surface:
        return self.surfaces[0]

    @property
    def S(self) -> float:
        return self.ref_area or self.main.area

    @property
    def b(self) -> float:
        return self.ref_span or self.main.span

    @property
    def c(self) -> float:
        return self.ref_chord or self.main.mac[0]

    def default_ref_point(self) -> np.ndarray:
        """Moment reference: the CG if given, else the quarter-chord of the main wing's MAC."""
        if self.cg is not None:
            return np.array([self.cg[0], 0.0, self.cg[1]])
        mac, xle = self.main.mac
        p = self.main.position
        return np.array([p[0] + xle + 0.25 * mac, 0.0, p[2]])


def tail_volumes(plane: Plane) -> list[dict]:
    """Tail volume coefficient of every surface after the main wing.

    A surface whose root segment has a dihedral of 45 deg or more counts as a fin:
    Vv = Sv lv / (S b); any other as a horizontal tail: Vh = Sh lh / (S c). The arms run
    from the quarter chord of the main wing's MAC to the quarter chord of the surface's MAC.
    """
    def x_c4(surf: Surface) -> float:
        mac, xle = surf.mac
        return surf.position[0] + xle + 0.25 * mac

    x_w = x_c4(plane.main)
    out = []
    for s in plane.surfaces[1:]:
        vertical = abs(s.sections[0].dihedral) >= 45.0
        arm = x_c4(s) - x_w
        vol = s.area * arm / (plane.S * (plane.b if vertical else plane.c))
        out.append({"surface": s.name, "kind": "vertical" if vertical else "horizontal",
                    "area": s.area, "arm": arm, "volume": vol})
    return out


def _num(d: dict, key: str, default=None, required=False):
    if key not in d:
        if required:
            raise ValueError(f"missing field '{key}' in {d}")
        return default
    return float(d[key])


def plane_from_dict(d: dict, base_dir: str = ".") -> Plane:
    surfaces = []
    for i, sd in enumerate(d.get("surfaces") or []):
        secs = []
        for s in sd.get("sections") or []:
            secs.append(
                Section(
                    y=_num(s, "y", required=True),
                    chord=_num(s, "chord", required=True),
                    offset=_num(s, "offset", 0.0),
                    dihedral=_num(s, "dihedral", 0.0),
                    twist=_num(s, "twist", 0.0),
                    foil=str(s.get("foil", "flat")),
                    ny=int(s["ny"]) if "ny" in s else None,
                )
            )
        name = sd.get("name", f"surface{i + 1}")
        if len(secs) < 2:
            raise ValueError(f"surface '{name}' needs at least two sections")
        if any(b.y <= a.y for a, b in zip(secs, secs[1:])):
            raise ValueError(f"surface '{name}': section y positions must increase")
        if any(s.chord <= 0 for s in secs):
            raise ValueError(f"surface '{name}': chords must be positive")
        pos = tuple(float(v) for v in sd.get("position", (0, 0, 0)))
        controls = []
        for cd in sd.get("controls") or []:
            ctl = Control(name=str(cd["name"]), y0=_num(cd, "y0", required=True), y1=_num(cd, "y1", required=True),
                          hinge=_num(cd, "hinge", 0.75), symmetric=bool(cd.get("symmetric", True)))
            if not (ctl.y1 > ctl.y0 and 0.0 < ctl.hinge < 1.0):
                raise ValueError(f"surface '{name}', control '{ctl.name}': need y1 > y0 and 0 < hinge < 1")
            controls.append(ctl)
        surfaces.append(
            Surface(
                name=name,
                sections=secs,
                position=pos,
                tilt=float(sd.get("tilt", 0.0)),
                mirror=bool(sd.get("mirror", True)),
                nx=int(sd.get("nx", 8)),
                controls=controls,
            )
        )
    if not surfaces:
        raise ValueError("the plane has no surfaces")
    ref = d.get("reference") or {}
    cg = d.get("cg")
    return Plane(
        name=str(d.get("name", "plane")),
        surfaces=surfaces,
        mass=float(d["mass"]) if d.get("mass") is not None else None,
        cg=(float(cg[0]), float(cg[1]) if len(cg) > 1 else 0.0) if cg is not None else None,
        ref_area=_num(ref, "area"),
        ref_span=_num(ref, "span"),
        ref_chord=_num(ref, "chord"),
        base_dir=base_dir,
    )


def load_plane(path: str) -> Plane:
    with open(path) as f:
        d = json.load(f)
    return plane_from_dict(d, base_dir=os.path.dirname(os.path.abspath(path)))


def plane_to_dict(p: Plane) -> dict:
    out = {"name": p.name}
    if p.mass is not None:
        out["mass"] = p.mass
    if p.cg is not None:
        out["cg"] = list(p.cg)
    ref = {k: v for k, v in (("area", p.ref_area), ("span", p.ref_span), ("chord", p.ref_chord)) if v}
    if ref:
        out["reference"] = ref
    out["surfaces"] = []
    for s in p.surfaces:
        out["surfaces"].append(
            {
                "name": s.name,
                "position": list(s.position),
                "tilt": s.tilt,
                "mirror": s.mirror,
                "nx": s.nx,
                "sections": [
                    {k: v for k, v in sec.__dict__.items() if v is not None} for sec in s.sections
                ],
            }
        )
        if s.controls:
            out["surfaces"][-1]["controls"] = [dict(c.__dict__) for c in s.controls]
    return out


def simple_wing(span, root_chord, tip_chord=None, sweep=0.0, dihedral=0.0, twist=0.0, foil="flat",
                tip_foil=None, nx=8, ny=20, name="wing") -> Plane:
    """A straight-tapered wing. sweep is the leading-edge sweep in degrees, twist the tip twist."""
    tip_chord = root_chord if tip_chord is None else tip_chord
    half = span / 2.0
    secs = [
        Section(0.0, root_chord, 0.0, dihedral, 0.0, foil, ny),
        Section(half, tip_chord, half * math.tan(math.radians(sweep)), 0.0, twist, tip_foil or foil),
    ]
    return Plane(name=name, surfaces=[Surface("wing", secs, nx=nx)])


# --------------------------------------------------------------------------- airfoil camber

_CAMBER_CACHE: dict[str, tuple[np.ndarray, np.ndarray]] = {}
XS = 0.5 * (1 - np.cos(np.linspace(0.0, math.pi, 81)))  # chordwise stations for camber tables


def camber_from_coords(x, y) -> np.ndarray:
    """Mean camber line z/c at XS from Selig-ordered coordinates (TE, upper, LE, lower, TE)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ile = int(np.argmin(x))
    xle, yle = x[ile], y[ile]
    chord = x.max() - xle
    xn, yn = (x - xle) / chord, (y - yle) / chord
    xu, yu = xn[: ile + 1][::-1], yn[: ile + 1][::-1]
    xl, yl = xn[ile:], yn[ile:]
    ou, ol = np.argsort(xu, kind="stable"), np.argsort(xl, kind="stable")
    zu = np.interp(XS, xu[ou], yu[ou])
    zl = np.interp(XS, xl[ol], yl[ol])
    z = 0.5 * (zu + zl)
    # chord line from LE to TE mid-point: remove any residual incidence of the coordinates
    return z - XS * z[-1]


def _read_dat(path: str) -> tuple[list[float], list[float]]:
    xs, ys = [], []
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    pairs = []
    for ln in lines:
        parts = ln.replace(",", " ").split()
        if len(parts) >= 2:
            try:
                pairs.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue
    # Lednicer format: first pair holds the point counts of each surface
    if pairs and pairs[0][0] > 1.5 and pairs[0][1] > 1.5:
        nu, nl = int(pairs[0][0]), int(pairs[0][1])
        up, lo = pairs[1 : 1 + nu], pairs[1 + nu : 1 + nu + nl]
        pairs = up[::-1] + lo[1:]
    for a, b in pairs:
        xs.append(a)
        ys.append(b)
    if len(xs) < 5:
        raise ValueError(f"could not read airfoil coordinates from {path}")
    return xs, ys


def resolve_foil(spec: str, base_dir: str = ".") -> str:
    """Return a canonical foil spec: 'flat', 'nacaXXXX' or an absolute .dat path."""
    s = spec.strip()
    if s.lower() in ("flat", "plate", "none", ""):
        return "flat"
    for cand in (os.path.join(base_dir, s), s):
        if os.path.isfile(cand):
            return os.path.abspath(cand)
    from .xfoil import parse_foil

    f = parse_foil(s)  # raises with a clear message when neither NACA nor a file
    return f"naca{f.value}" if f.kind == "naca" else f.value


def camber_of(spec: str) -> np.ndarray:
    """z/c of the mean line at XS for a canonical foil spec."""
    if spec in _CAMBER_CACHE:
        return _CAMBER_CACHE[spec]
    if spec == "flat":
        z = np.zeros_like(XS)
    elif spec.startswith("naca"):
        from .xfoil import parse_foil, run_geometry

        g = run_geometry(parse_foil(spec))
        z = camber_from_coords(g.x, g.y)
    else:
        z = camber_from_coords(*_read_dat(spec))
    _CAMBER_CACHE[spec] = z
    return z


# --------------------------------------------------------------------------- lattice


@dataclass
class Lattice:
    # per panel (N)
    A: np.ndarray  # bound vortex start (N,3)
    B: np.ndarray  # bound vortex end (N,3)
    cp: np.ndarray  # control points (N,3)
    normal: np.ndarray  # unit normals (N,3)
    strip_of: np.ndarray  # strip index of each panel (N,)
    # per strip (M)
    strip_surface: np.ndarray  # surface index (M,)
    strip_y: np.ndarray  # y of the strip centre (quarter chord) (M,)
    strip_z: np.ndarray
    strip_x: np.ndarray  # x of the strip quarter chord
    strip_chord: np.ndarray
    strip_width: np.ndarray  # length of the strip in the y-z plane
    strip_dir: np.ndarray  # unit vector A->B of the strip (M,3)
    strip_foils: list[dict] = field(default_factory=list)  # {canonical foil: weight} per strip
    strip_pa: np.ndarray | None = None  # quarter-chord point of the strip's A edge (M,3)
    strip_pb: np.ndarray | None = None  # quarter-chord point of the strip's B edge (M,3)
    # corners for drawing: per strip the LE and TE points of edges A and B (M,4,3)
    strip_outline: np.ndarray | None = None
    # for control surfaces: unit chordwise tangent of each panel (aft, normal to it), the chord
    # fractions it spans, and per strip its span interval along its surface and its side
    tangent: np.ndarray | None = None  # (N,3)
    panel_xc: np.ndarray | None = None  # (N,2) chord fractions of the panel's leading and trailing edges
    strip_s: np.ndarray | None = None  # (M,2) unrolled span interval from the surface root
    strip_side: np.ndarray | None = None  # (M,) +1 for the defined half, -1 for the mirror image

    @property
    def n(self) -> int:
        return len(self.A)


SPAN_SPACING = "cosine"  # per segment; also "auto" (sine on the tip segment, uniform inboard), "uniform", "sine"


def _spacing_fn(kind: str):
    """Map a uniform parameter u in [0, 1] to a spanwise position t in [0, 1]."""
    if kind == "cosine":
        return lambda u: 0.5 * (1 - np.cos(math.pi * u))
    if kind == "sine":  # refined at the outboard end only (half of a full-span cosine)
        return lambda u: np.sin(0.5 * math.pi * u)
    return lambda u: u


def _rot_y(v: np.ndarray, angle_deg: float, about: np.ndarray) -> np.ndarray:
    """Rotate points nose-up by angle about a spanwise (y) axis through `about`."""
    t = math.radians(angle_deg)
    c, s = math.cos(t), math.sin(t)
    d = v - about
    x = d[..., 0] * c + d[..., 2] * s
    z = -d[..., 0] * s + d[..., 2] * c
    out = d.copy()
    out[..., 0], out[..., 2] = x, z
    return out + about


def _surface_edges(surf: Surface, plane: Plane, default_ny: int):
    """Spanwise stations of one half surface, root to tip: (points (nx+1,3), chord, {foil: weight}).

    Even indices are vortex edges; odd indices are the control-point stations between them.
    """
    secs = surf.sections
    foils = [resolve_foil(s.foil, plane.base_dir) for s in secs]
    # leading-edge positions of the sections, along the unrolled span with dihedral
    le = [np.array([secs[0].offset, secs[0].y, 0.0])]
    for s0, s1 in zip(secs, secs[1:]):
        ds = s1.y - s0.y
        d = math.radians(s0.dihedral)
        prev = le[-1]
        le.append(np.array([s1.offset, prev[1] + ds * math.cos(d), prev[2] + ds * math.sin(d)]))
    total = secs[-1].y - secs[0].y
    edges = []
    xi = np.linspace(0.0, 1.0, surf.nx + 1)
    for k, (s0, s1) in enumerate(zip(secs, secs[1:])):
        ny = s0.ny or max(2, round(default_ny * (s1.y - s0.y) / total))
        kind = SPAN_SPACING
        if kind == "auto":
            kind = "sine" if k == len(secs) - 2 else "uniform"
        elif kind == "cosine" and k == 0 and surf.mirror and abs(secs[0].y) < 1e-12:
            # the plane of symmetry needs no refinement (the loading is smooth across it):
            # refine the root segment toward its outboard end only, which for a single-segment
            # wing is the classic full-span cosine distribution
            kind = "sine"
        # vortex edges at u = j/ny, control-point stations at the parametric mid-points
        # (u = (j + 1/2)/ny): the semi-circle rule, which converges much faster near the tips
        ts = _spacing_fn(kind)(np.arange(2 * ny + 1) / (2.0 * ny))
        for j, t in enumerate(ts):
            if k > 0 and j == 0:
                continue  # shared with the previous segment
            t = float(t)
            p_le = (1 - t) * le[k] + t * le[k + 1]
            chord = (1 - t) * s0.chord + t * s1.chord
            twist = (1 - t) * s0.twist + t * s1.twist
            # local "up" of the section: perpendicular to the segment in the y-z plane;
            # at a section joining two segments use the bisector of both dihedrals
            dih = s0.dihedral
            if j == 2 * ny and k + 1 < len(secs) - 1:
                dih = 0.5 * (s0.dihedral + s1.dihedral)
            elif k == 0 and j == 0 and surf.mirror and abs(secs[0].y) < 1e-12:
                # the root of a mirrored surface joins its own mirror image: the bisector of
                # +dihedral and -dihedral is vertical, so both halves share the same root edge
                dih = 0.0
            dr = math.radians(dih)
            up = np.array([0.0, -math.sin(dr), math.cos(dr)])
            zc = (1 - t) * camber_of(foils[k]) + t * camber_of(foils[k + 1])
            # section points: chordwise station, camber, twist about the quarter chord
            dx = (xi - 0.25) * chord
            dz = np.interp(xi, XS, zc) * chord
            tw = math.radians(twist)
            xr = 0.25 * chord + dx * math.cos(tw) + dz * math.sin(tw)
            zr = -dx * math.sin(tw) + dz * math.cos(tw)
            pts = p_le[None, :] + np.outer(xr, [1.0, 0.0, 0.0]) + np.outer(zr, up)
            blend: dict[str, float] = {}
            for f, w in ((foils[k], 1.0 - t), (foils[k + 1], t)):
                if w > 0:
                    blend[f] = blend.get(f, 0.0) + w
            edges.append((pts, chord, blend, s0.y + t * (s1.y - s0.y)))
    # surface tilt about the root leading edge, then translation
    root = le[0].copy()
    pos = np.asarray(surf.position, float)
    return [(_rot_y(pts, surf.tilt, root) + pos, chord, blend, sp) for pts, chord, blend, sp in edges]


def build_lattice(plane: Plane, ny: int = 20) -> Lattice:
    """Panel the plane. ny is the default number of spanwise panels per half surface."""
    A, B, CP, NRM, STRIP, TAN, XC = [], [], [], [], [], [], []
    s_surf, s_y, s_z, s_x, s_c, s_w, s_dir, s_foils, s_out = [], [], [], [], [], [], [], [], []
    s_pa, s_pb, s_s, s_side = [], [], [], []
    for si, surf in enumerate(plane.surfaces):
        edges = _surface_edges(surf, plane, ny)
        halves = [edges]
        if surf.mirror:
            mirrored = []
            for pts, chord, blend, sp in edges:
                q = pts.copy()
                q[:, 1] *= -1
                mirrored.append((q, chord, blend, sp))
            halves.append(mirrored)
        for h, half in enumerate(halves):
            for e in range(0, len(half) - 2, 2):
                # strip between vortex edges e and e+2, control points on station e+1;
                # A must be the edge with the smaller y (smaller z for a fin)
                ea, em, eb = (half[e], half[e + 1], half[e + 2]) if h == 0 else (half[e + 2], half[e + 1], half[e])
                pa, pm, pb = ea[0], em[0], eb[0]
                m_idx = len(s_y)
                xi = np.linspace(0.0, 1.0, surf.nx + 1)
                for m in range(surf.nx):
                    a0, a1, b0, b1 = pa[m], pa[m + 1], pb[m], pb[m + 1]
                    qa = a0 + 0.25 * (a1 - a0)
                    qb = b0 + 0.25 * (b1 - b0)
                    A.append(qa)
                    B.append(qb)
                    CP.append(pm[m] + 0.75 * (pm[m + 1] - pm[m]))
                    chord_vec = pm[m + 1] - pm[m]
                    nrm = np.cross(chord_vec, qb - qa)
                    NRM.append(nrm / np.linalg.norm(nrm))
                    TAN.append(chord_vec / np.linalg.norm(chord_vec))  # normal to nrm by construction
                    XC.append((xi[m], xi[m + 1]))
                    STRIP.append(m_idx)
                span_vec = pb[0] - pa[0]
                span_vec[0] = 0.0
                width = float(np.linalg.norm(span_vec))
                quarter = pm[0] + 0.25 * (pm[-1] - pm[0])
                s_surf.append(si)
                s_x.append(quarter[0])
                s_y.append(quarter[1])
                s_z.append(quarter[2])
                s_c.append(em[1])
                s_w.append(width)
                s_dir.append(span_vec / width)
                s_foils.append(dict(em[2]))
                s_pa.append(pa[0] + 0.25 * (pa[-1] - pa[0]))
                s_pb.append(pb[0] + 0.25 * (pb[-1] - pb[0]))
                s_out.append(np.array([pa[0], pa[-1], pb[-1], pb[0]]))
                s_s.append((min(ea[3], eb[3]), max(ea[3], eb[3])))
                s_side.append(1 if h == 0 else -1)
    return Lattice(
        A=np.array(A),
        B=np.array(B),
        cp=np.array(CP),
        normal=np.array(NRM),
        strip_of=np.array(STRIP),
        strip_surface=np.array(s_surf),
        strip_y=np.array(s_y),
        strip_z=np.array(s_z),
        strip_x=np.array(s_x),
        strip_chord=np.array(s_c),
        strip_width=np.array(s_w),
        strip_dir=np.array(s_dir),
        strip_foils=s_foils,
        strip_outline=np.array(s_out),
        strip_pa=np.array(s_pa),
        strip_pb=np.array(s_pb),
        tangent=np.array(TAN),
        panel_xc=np.array(XC),
        strip_s=np.array(s_s),
        strip_side=np.array(s_side),
    )


def control_weights(plane: Plane, lat: Lattice) -> dict[str, np.ndarray]:
    """Per control name, the signed fraction of each panel that lies on the hinged part (N,).

    The fraction is the chordwise share of the panel aft of the hinge times the spanwise share
    of its strip inside [y0, y1]; the sign is -1 on the mirror half of an antisymmetric control.
    Put the hinge on a panel boundary (hinge = k / nx) and section breaks at y0, y1 for the
    cleanest result.
    """
    out: dict[str, np.ndarray] = {}
    for si, surf in enumerate(plane.surfaces):
        for ctl in surf.controls:
            w = out.setdefault(ctl.name, np.zeros(lat.n))
            strips = np.nonzero(lat.strip_surface == si)[0]
            for k in strips:
                s0, s1 = lat.strip_s[k]
                span = max(0.0, min(s1, ctl.y1) - max(s0, ctl.y0)) / max(s1 - s0, 1e-12)
                if span <= 0:
                    continue
                sign = 1.0 if (ctl.symmetric or lat.strip_side[k] > 0) else -1.0
                pan = np.nonzero(lat.strip_of == k)[0]
                x0, x1 = lat.panel_xc[pan, 0], lat.panel_xc[pan, 1]
                chordwise = np.clip((x1 - np.maximum(x0, ctl.hinge)) / (x1 - x0), 0.0, 1.0)
                w[pan] += sign * span * chordwise
    return out


def control_names(plane: Plane) -> list[str]:
    names: list[str] = []
    for s in plane.surfaces:
        for c in s.controls:
            if c.name not in names:
                names.append(c.name)
    return names


# --------------------------------------------------------------------------- Biot-Savart


def _segments(P: np.ndarray, A: np.ndarray, B: np.ndarray, rc2: float) -> np.ndarray:
    """Velocity at points P (M,3) induced by unit-strength segments A->B (N,3): (M,N,3).

    Regularised with a small core: |r1 x r2|^2 + rc^2 |r0|^2 in the denominator.
    """
    r0 = B - A
    r1 = P[:, None, :] - A[None, :, :]
    r2 = P[:, None, :] - B[None, :, :]
    cr = np.cross(r1, r2)
    cr2 = np.einsum("mnk,mnk->mn", cr, cr)
    n1 = np.maximum(np.linalg.norm(r1, axis=-1), 1e-12)
    n2 = np.maximum(np.linalg.norm(r2, axis=-1), 1e-12)
    dot = np.einsum("nk,mnk->mn", r0, r1 / n1[..., None] - r2 / n2[..., None])
    r0sq = np.einsum("nk,nk->n", r0, r0)[None, :]
    k = dot / (FOUR_PI * (cr2 + rc2 * r0sq))
    return cr * k[..., None]


def horseshoe_velocity(P: np.ndarray, lat: Lattice, far: float, rc2: float) -> np.ndarray:
    """(M,N,3) velocity at P from every panel's horseshoe of unit circulation."""
    ex = np.array([far, 0.0, 0.0])
    v = _segments(P, lat.A + ex, lat.A, rc2)
    v += _segments(P, lat.A, lat.B, rc2)
    v += _segments(P, lat.B, lat.B + ex, rc2)
    return v


# --------------------------------------------------------------------------- solver


@dataclass
class VLMResult:
    alpha: float
    CL: float
    CDi: float
    Cm: float
    CY: float
    gamma: np.ndarray  # panel circulations for V = 1 (N,)
    strip_cl: np.ndarray  # local lift coefficient of each strip (M,)
    strip_gamma: np.ndarray  # strip circulation for V = 1 (M,)
    strip_ai: np.ndarray  # induced angle at each strip from the Trefftz plane, deg (M,)
    beta: float = 0.0  # sideslip, deg (wind from the right positive)
    Cl_roll: float = 0.0  # rolling moment / (q S b), right wing down positive (body axes)
    Cn: float = 0.0  # yawing moment / (q S b), nose right positive (body axes)
    # the same in stability axes (x along the free stream projected on the plane of symmetry),
    # the axes for lateral control and handling: body-axis yaw mixes in roll times sin(alpha)
    Cl_roll_s: float = 0.0
    Cn_s: float = 0.0


class VLM:
    """Solve the lattice once (LU of the influence matrix) and evaluate any angle of attack.

    deflections: {control name: deg} for the controls defined on the plane's surfaces. As in AVL,
    a deflection tilts the panel normals of the hinged part (the geometry and wake stay put),
    which is accurate for the small angles of trim and control derivatives.
    """

    def __init__(self, plane: Plane, ny: int = 20, ref_point=None, deflections: dict | None = None):
        self.plane = plane
        self.ny = ny
        self.lat = build_lattice(plane, ny)
        self.ref = np.asarray(ref_point if ref_point is not None else plane.default_ref_point(), float)
        lat = self.lat
        size = max(plane.b, plane.c, 1e-6)
        self.far = 1.0e3 * size
        self.rc2 = (1.0e-4 * size) ** 2
        self.aic3 = horseshoe_velocity(lat.cp, lat, self.far, self.rc2)
        # unit-strength induced velocities at the bound-vortex midpoints, for the forces
        mid = 0.5 * (lat.A + lat.B)
        self.w_mid = horseshoe_velocity(mid, lat, self.far, self.rc2)
        self.mid = mid
        self.l_vec = lat.B - lat.A
        self.base_normal = lat.normal.copy()
        self.weights = control_weights(plane, lat)
        self._trefftz_setup()
        self._factor(deflections or {})
        if not self.weights:
            self.aic3 = None  # no controls: the normals never change, so free the (N,N,3) tensor

    def _factor(self, deflections: dict):
        unknown = sorted(set(deflections) - set(self.weights))
        if unknown:
            raise ValueError(f"unknown control(s) {unknown}; the plane defines {sorted(self.weights) or 'none'}")
        lat = self.lat
        ang = np.zeros(lat.n)
        for name, deg in deflections.items():
            ang += self.weights[name] * math.radians(float(deg))
        self.deflections = {k: float(v) for k, v in deflections.items()}
        if self.aic3 is not None:
            lat.normal = np.cos(ang)[:, None] * self.base_normal + np.sin(ang)[:, None] * lat.tangent
            self.aic = np.einsum("mnk,mk->mn", self.aic3, lat.normal)
        # base solutions for a unit free stream along x, y and z, and for unit rotation rates
        # about x, y and z through the reference point: any alpha, sideslip and rate combines them
        rcp = lat.cp - self.ref[None, :]
        rhs = np.concatenate([-lat.normal] + [np.einsum("mk,mk->m", np.cross(e, rcp), lat.normal)[:, None]
                                              for e in np.eye(3)], axis=1)
        sol = np.linalg.solve(self.aic, rhs).T
        self.g_x, self.g_y, self.g_z = sol[:3]
        self.g_wx, self.g_wy, self.g_wz = sol[3:]

    def deflected(self, deflections: dict) -> "VLM":
        """A copy of this solver with other control deflections (reuses the influence tensors)."""
        import copy

        other = copy.copy(self)
        other.lat = copy.copy(self.lat)
        other._factor(deflections)
        return other

    def _trefftz_setup(self):
        """Trefftz plane: one pair of trailing vortices per strip, at its quarter-chord edge points.

        Using the strip (not every chordwise panel) keeps camber and twist from scattering the
        wake vortices vertically, which spoils the induced drag of the narrow tip strips.
        """
        lat = self.lat
        pa = lat.strip_pa[:, 1:]
        pb = lat.strip_pb[:, 1:]
        M = len(lat.strip_y)
        centres = np.stack([lat.strip_y, lat.strip_z], axis=1)
        rc2 = self.rc2

        def v2d(P, Q):  # velocity at P (M,2) from unit vortices (+x) at Q (N,2): (M,N,2)
            r = P[:, None, :] - Q[None, :, :]
            d2 = np.einsum("mnk,mnk->mn", r, r) + rc2
            return np.stack([-r[..., 1], r[..., 0]], axis=-1) / (2 * math.pi * d2)[..., None]

        # leg at B has circulation +gamma along +x, leg at A has -gamma
        self.tz = v2d(centres, pb) - v2d(centres, pa)  # (M,M,2)
        s = lat.strip_dir[:, 1:]
        self.tz_n = np.stack([-s[:, 1], s[:, 0]], axis=1)  # strip normal in the y-z plane (M,2)
        self.strip_matrix = np.zeros((M, lat.n))
        self.strip_matrix[lat.strip_of, np.arange(lat.n)] = 1.0

    def solve(self, alpha_deg: float, beta_deg: float = 0.0, p: float = 0.0, q: float = 0.0,
              r: float = 0.0, stability_axes: bool = False) -> VLMResult:
        """Solve at angle of attack alpha and sideslip beta (deg), with optional body rates.

        Axes: x downstream, y to the right wing, z up. Positive beta is wind from the right,
        so the free stream has a -y component. The trailing legs stay along +x, which is the
        usual small-sideslip approximation. Rolling and yawing moments are returned in the
        conventional body-axis sense (right wing down, nose right), about the reference point.
        p, q, r are the non-dimensional roll, pitch and yaw rates p b/2V, q c/2V, r b/2V in the
        conventional sense (right wing down, nose up, nose right), about the reference point;
        with stability_axes, p and r are about the stability axes instead of the body axes.
        """
        lat = self.lat
        a, bta = math.radians(alpha_deg), math.radians(beta_deg)
        if stability_axes:
            p, r = p * math.cos(a) - r * math.sin(a), p * math.sin(a) + r * math.cos(a)
        vinf = np.array([math.cos(a) * math.cos(bta), -math.sin(bta), math.sin(a) * math.cos(bta)])
        gamma = self.g_x * vinf[0] + self.g_y * vinf[1] + self.g_z * vinf[2]
        b_ref, c_ref = self.plane.b, self.plane.c
        # angular velocity in these axes (x aft, z up) for V = 1
        omega = np.array([-2.0 * p / b_ref, 2.0 * q / c_ref, -2.0 * r / b_ref])
        if omega.any():
            gamma = gamma + self.g_wx * omega[0] + self.g_wy * omega[1] + self.g_wz * omega[2]
        # Kutta-Joukowski on bound segments with local velocity (rho = 1, V = 1); a rotating
        # plane sees the extra relative wind -omega x r
        vloc = vinf[None, :] + np.einsum("mnk,n->mk", self.w_mid, gamma)
        if omega.any():
            vloc = vloc - np.cross(omega[None, :], self.mid - self.ref[None, :])
        F = gamma[:, None] * np.cross(vloc, self.l_vec)
        lift_dir = np.array([-math.sin(a), 0.0, math.cos(a)])
        qd, S, c = 0.5, self.plane.S, self.plane.c
        Ftot = F.sum(axis=0)
        CL = float(Ftot @ lift_dir) / (qd * S)
        CY = float(Ftot[1]) / (qd * S)
        mom = np.cross(self.mid - self.ref[None, :], F).sum(axis=0)
        Cm = float(mom[1]) / (qd * S * c)
        # x is aft and z up here, so the conventional roll (about x forward) and yaw (about z down)
        # moments are the negatives of the components in these axes
        b = self.plane.b
        Cl_roll = -float(mom[0]) / (qd * S * b)
        Cn = -float(mom[2]) / (qd * S * b)
        Cl_s = Cl_roll * math.cos(a) + Cn * math.sin(a)
        Cn_s = Cn * math.cos(a) - Cl_roll * math.sin(a)
        # Trefftz-plane induced drag
        strip_gamma = self.strip_matrix @ gamma
        vt = np.einsum("mnk,n->mk", self.tz, strip_gamma)  # induced velocity at strip centres
        vn = np.einsum("mk,mk->m", vt, self.tz_n)  # positive = upwash
        Di = -0.5 * float(np.sum(strip_gamma * vn * lat.strip_width))
        CDi = Di / (qd * S)
        # local lift coefficient of each strip
        Fs = self.strip_matrix @ F
        ldir = np.cross(vinf[None, :], lat.strip_dir)
        ldir /= np.linalg.norm(ldir, axis=1)[:, None]
        strip_cl = np.einsum("mk,mk->m", Fs, ldir) / (qd * lat.strip_chord * lat.strip_width)
        # Trefftz downwash is twice the downwash at the lifting line
        strip_ai = np.degrees(np.arctan(0.5 * vn))
        return VLMResult(alpha_deg, CL, CDi, Cm, CY, gamma, strip_cl, strip_gamma, strip_ai,
                         beta_deg, Cl_roll, Cn, Cl_s, Cn_s)
