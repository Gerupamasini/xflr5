"""Tests for the 3D solver (vlm.py) and the wing analysis (wing.py).

The inviscid checks compare with published results and need only numpy; the viscous
checks run XFoil and are skipped when it is not installed.
"""

import json
import math
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from xflkit import vlm, wing, xfoil  # noqa: E402
from xflkit.vlm import VLM, Plane, Section, Surface, simple_wing  # noqa: E402

HAVE_SOLVER = bool(shutil.which(xfoil.XFOIL_BIN)) and bool(shutil.which("Xvfb") or os.environ.get("DISPLAY"))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def lift_slope(plane, ref=None, a=4.0):
    v = VLM(plane, ref_point=ref)
    r0, r1 = v.solve(0.0), v.solve(a)
    return (r1.CL - r0.CL) / math.radians(a), (r1.Cm - r0.Cm) / math.radians(a), r1, v


def naca4_dat(path, m=0.04, p=0.4, t=0.12, n=60):
    """Write NACA mpxx coordinates (Selig order) without XFoil."""
    beta = np.linspace(0, math.pi, n)
    x = 0.5 * (1 - np.cos(beta))
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    yc = np.where(x < p, m / p**2 * (2 * p * x - x**2), m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * x - x**2))
    xu, yu = x[::-1], (yc + yt)[::-1]
    xl, yl = x[1:], (yc - yt)[1:]
    with open(path, "w") as f:
        f.write("naca test\n")
        for a, b in zip(np.concatenate([xu, xl]), np.concatenate([yu, yl])):
            f.write(f"{a:.6f} {b:.6f}\n")


class InviscidBenchmarks(unittest.TestCase):
    def test_warren12(self):
        # Warren-12 planform, a standard VLM test case: CL_alpha = 2.743/rad,
        # Cm_alpha = -3.10/rad about the apex with reference chord 1.
        semi = math.sqrt(2.0)
        sec = [Section(0.0, 1.5, 0.0), Section(semi, 0.5, semi * math.tan(math.radians(53.54)))]
        plane = Plane("warren12", [Surface("w", sec)], ref_chord=1.0)
        cla, cma, _, _ = lift_slope(plane, ref=[0, 0, 0])
        self.assertAlmostEqual(cla, 2.743, delta=0.03)
        self.assertAlmostEqual(cma, -3.10, delta=0.05)

    def test_rectangular_wing_converged_at_default_mesh(self):
        # converged lifting-surface values for AR 6 (see the convergence study in the docs)
        cla, cma, r, _ = lift_slope(simple_wing(6.0, 1.0))
        self.assertAlmostEqual(cla, 4.20, delta=0.05)
        e = r.CL**2 / (math.pi * 6 * r.CDi)
        self.assertTrue(0.975 < e < 0.99, e)
        self.assertAlmostEqual(cma, 0.0, delta=0.05)  # aerodynamic centre near c/4

    def test_elliptic_wing_has_unit_span_efficiency(self):
        A, b = 8.0, 8.0
        c0 = 4 * b / (math.pi * A)
        secs = []
        for th in np.linspace(0, math.pi / 2, 41):
            y = (b / 2) * math.sin(th)
            c = max(c0 * math.sqrt(max(0.0, 1 - (2 * y / b) ** 2)), 1e-3 * c0)
            secs.append(Section(y=y, chord=c, offset=0.25 * (c0 - c), ny=2))
        _, _, r, v = lift_slope(Plane("ell", [Surface("w", secs, nx=4)]))
        e = r.CL**2 / (math.pi * A * r.CDi)
        self.assertTrue(0.99 < e <= 1.005, e)

    def test_symmetry(self):
        r = VLM(simple_wing(4.0, 0.5, 0.3, sweep=20, dihedral=5)).solve(5.0)
        self.assertAlmostEqual(r.CY, 0.0, places=6)
        self.assertAlmostEqual(VLM(simple_wing(4.0, 0.5)).solve(0.0).CL, 0.0, places=10)

    def test_cambered_root_with_dihedral(self):
        # regression: camber offsets on a dihedral wing used to make the two halves cross at
        # the root, giving one absurd strip
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "n4412.dat")
            naca4_dat(path)
            v = VLM(simple_wing(2.0, 0.25, 0.15, dihedral=6, foil=path))
            r0, r1 = v.solve(0.0), v.solve(4.0)
        self.assertLess(r1.strip_cl.max(), 1.3 * np.median(r1.strip_cl))
        alpha0 = -r0.CL / ((r1.CL - r0.CL) / 4.0)
        self.assertAlmostEqual(alpha0, -4.15, delta=0.5)  # thin-airfoil zero-lift angle of a 4412

    def test_sideslip_dihedral_effect(self):
        # rectangular AR 6, 5 deg dihedral: DATCOM gives Cl_beta / Gamma of about -0.72 per rad^2
        v = VLM(simple_wing(6.0, 1.0, dihedral=5.0))
        rp, rm = v.solve(4.0, 2.0), v.solve(4.0, -2.0)
        clb = (rp.Cl_roll - rm.Cl_roll) / math.radians(4.0)
        self.assertAlmostEqual(clb / math.radians(5.0), -0.72, delta=0.08)
        r0 = v.solve(4.0)
        self.assertAlmostEqual(r0.Cl_roll, 0.0, places=8)
        self.assertAlmostEqual(r0.Cn, 0.0, places=8)
        # sideslip leaves the symmetric results unchanged to first order
        self.assertAlmostEqual(rp.CL, r0.CL, delta=0.01 * r0.CL)

    def test_fin_gives_weathercock_stability(self):
        p = vlm.load_plane(os.path.join(ROOT, "examples", "glider.json"))
        v = VLM(p)
        rp, rm = v.solve(3.0, 2.0), v.solve(3.0, -2.0)
        self.assertGreater(rp.Cn - rm.Cn, 0)  # Cn_beta > 0
        self.assertLess(rp.CY - rm.CY, 0)  # CY_beta < 0
        self.assertLess(rp.Cl_roll - rm.Cl_roll, 0)  # dihedral: Cl_beta < 0

    def test_flap_effectiveness(self):
        # full-span plain flap on a high-AR flat wing: dCL/d(delta) over dCL/d(alpha) is the
        # thin-airfoil flap effectiveness tau = 1 - (theta_h - sin theta_h) / pi (0.609 for 25% chord)
        p = simple_wing(30.0, 1.0, nx=12, ny=30)
        p.surfaces[0].controls = [vlm.Control("flap", 0.0, 15.0, 0.75)]
        v = VLM(p)
        cla = (v.solve(2.0).CL - v.solve(-2.0).CL) / math.radians(4.0)
        up, down = v.deflected({"flap": 2.0}), v.deflected({"flap": -2.0})
        cld = (up.solve(0.0).CL - down.solve(0.0).CL) / math.radians(4.0)
        th = math.acos(1 - 2 * 0.75)
        self.assertAlmostEqual(cld / cla, 1 - (th - math.sin(th)) / math.pi, delta=0.03)
        self.assertAlmostEqual(v.solve(3.0).CL, v.deflected({}).solve(3.0).CL, places=12)

    def test_roll_rate_matches_antisymmetric_twist(self):
        # a wing rolling at p b/2V sees the same local incidence as a still wing whose halves are
        # twisted linearly to +-(p b/2V) at the tips; the left half is built with dihedral 180,
        # which turns it upside down, so its nose-down twist is also written as positive
        b, c, ph = 2.0, 0.25, 0.02

        def half(name, dih, tw):
            return Surface(name, [Section(0.0, c, 0.0, dih, 0.0, "flat", 24), Section(b / 2, c, 0.0, 0.0, tw, "flat")],
                           mirror=False, nx=6)

        ref = dict(ref_area=b * c, ref_span=b, ref_chord=c)
        rolling = VLM(Plane("r", [half("right", 0.0, 0.0), half("left", 180.0, 0.0)], **ref), ref_point=[c / 4, 0, 0])
        twisted = VLM(Plane("t", [half("right", 0.0, math.degrees(ph)), half("left", 180.0, math.degrees(ph))], **ref),
                      ref_point=[c / 4, 0, 0])
        a, t = rolling.solve(0.0, p=ph), twisted.solve(0.0)
        self.assertLess(a.Cl_roll, 0)  # roll damping
        self.assertAlmostEqual(a.Cl_roll, t.Cl_roll, delta=0.03 * abs(t.Cl_roll))
        self.assertAlmostEqual(a.CL, 0.0, places=8)

    def test_controls_and_rates_on_glider(self):
        p = vlm.load_plane(os.path.join(ROOT, "examples", "glider.json"))
        v = VLM(p)
        r0 = v.solve(4.0)
        ra = v.deflected({"aileron": 5.0}).solve(4.0)  # right trailing edge down
        self.assertAlmostEqual(ra.CL, r0.CL, delta=1e-3)  # antisymmetric
        self.assertLess(ra.Cl_roll_s, -0.01)  # rolls left
        self.assertGreater(ra.Cn_s, 0)  # adverse yaw, in stability axes
        re_ = v.deflected({"elevator": 5.0}).solve(4.0)  # trailing edge down
        self.assertGreater(re_.CL, r0.CL)
        self.assertLess(re_.Cm, r0.Cm - 0.05)  # nose down
        rr = v.deflected({"rudder": 5.0}).solve(4.0)  # trailing edge right
        self.assertGreater(rr.Cn_s, 0.002)  # nose right
        self.assertLess(rr.CY, 0)
        h = 0.02
        clp = (v.solve(4.0, p=h, stability_axes=True).Cl_roll_s - v.solve(4.0, p=-h, stability_axes=True).Cl_roll_s) / (2 * h)
        cnr = (v.solve(4.0, r=h, stability_axes=True).Cn_s - v.solve(4.0, r=-h, stability_axes=True).Cn_s) / (2 * h)
        clr = (v.solve(4.0, r=h, stability_axes=True).Cl_roll_s - v.solve(4.0, r=-h, stability_axes=True).Cl_roll_s) / (2 * h)
        cmq = (v.solve(4.0, q=h).Cm - v.solve(4.0, q=-h).Cm) / (2 * h)
        self.assertTrue(-0.8 < clp < -0.3, clp)
        self.assertLess(cnr, 0)
        self.assertGreater(clr, 0)  # the advancing wing lifts more
        self.assertLess(cmq, -5)
        with self.assertRaises(ValueError):
            v.deflected({"flap": 3.0})
        back = vlm.plane_from_dict(vlm.plane_to_dict(p))
        self.assertEqual([c.__dict__ for s in back.surfaces for c in s.controls],
                         [c.__dict__ for s in p.surfaces for c in s.controls])

    def test_tail_volumes(self):
        p = vlm.load_plane(os.path.join(ROOT, "examples", "glider.json"))
        t = {x["surface"]: x for x in vlm.tail_volumes(p)}
        self.assertEqual(t["elevator"]["kind"], "horizontal")
        self.assertEqual(t["fin"]["kind"], "vertical")
        self.assertAlmostEqual(t["elevator"]["area"], 0.05, places=6)
        mac, xle = p.main.mac
        lh = 0.80 + p.surfaces[1].mac[1] + 0.25 * p.surfaces[1].mac[0] - (xle + 0.25 * mac)
        self.assertAlmostEqual(t["elevator"]["volume"], 0.05 * lh / (p.S * p.c), places=9)
        self.assertAlmostEqual(t["fin"]["volume"], t["fin"]["area"] * t["fin"]["arm"] / (p.S * p.b), places=9)

    def test_plane_definition_errors(self):
        with self.assertRaises(ValueError):
            vlm.plane_from_dict({"surfaces": []})
        with self.assertRaises(ValueError):
            vlm.plane_from_dict({"surfaces": [{"sections": [{"y": 0, "chord": 1}]}]})
        with self.assertRaises(ValueError):
            vlm.plane_from_dict({"surfaces": [{"sections": [{"y": 1, "chord": 1}, {"y": 0, "chord": 1}]}]})

    def test_example_plane_loads(self):
        p = vlm.load_plane(os.path.join(ROOT, "examples", "glider.json"))
        self.assertEqual([s.name for s in p.surfaces], ["wing", "elevator", "fin"])
        self.assertAlmostEqual(p.S, 0.38, places=6)
        self.assertEqual(p.mass, 0.9)
        self.assertEqual([c.name for s in p.surfaces for c in s.controls], ["aileron", "elevator", "rudder"])


class PolarMeshTests(unittest.TestCase):
    def test_reynolds_ladder(self):
        self.assertEqual(wing.reynolds_grid(1.2e5, 2.0e5), [1e5, 1.6e5, 2.5e5])
        g = wing.reynolds_grid(2.4e4, 7.1e5)
        self.assertLessEqual(g[0], 2.4e4)
        self.assertGreaterEqual(g[-1], 7.1e5)

    def test_interpolation_and_stall_flag(self):
        def polar(re, cd0):
            rows = [{"alpha": a, "CL": 0.1 * a if a <= 12 else 1.2 - 0.05 * (a - 12), "CD": cd0 + 0.001 * a * a}
                    for a in range(-4, 16)]
            return {"reynolds": re, "rows": rows}

        fp = wing.FoilPolars("x", [polar(1e5, 0.02), polar(1e6, 0.01)])
        cd, clmax, out = fp.at(0.5, math.sqrt(1e5 * 1e6))  # half way in log Re
        self.assertAlmostEqual(cd, 0.015 + 0.025, places=6)
        self.assertAlmostEqual(clmax, 1.2)
        self.assertFalse(out)
        self.assertTrue(fp.at(1.3, 1e5)[2])  # beyond CL_max
        self.assertTrue(fp.at(0.5, 1e7)[2])  # beyond the Reynolds range


@unittest.skipUnless(HAVE_SOLVER, "xfoil / Xvfb not installed (run scripts/setup.sh)")
class ViscousTests(unittest.TestCase):
    def setUp(self):
        self._cache = tempfile.mkdtemp()
        self._old = os.environ.get("XDG_CACHE_HOME")
        os.environ["XDG_CACHE_HOME"] = self._cache

    def tearDown(self):
        if self._old is None:
            os.environ.pop("XDG_CACHE_HOME", None)
        else:
            os.environ["XDG_CACHE_HOME"] = self._old
        shutil.rmtree(self._cache, ignore_errors=True)

    def test_fixed_speed_wing(self):
        plane = simple_wing(1.6, 0.25, 0.15, twist=-2, dihedral=4, foil="naca2412")
        r = wing.analyze(plane, [0, 2, 4, 6], wing.Conditions(speed=12.0))
        rows = {row["alpha"]: row for row in r["rows"]}
        self.assertTrue(0.007 < rows[2]["CDv"] < 0.02, rows[2])
        self.assertTrue(0.95 < rows[4]["e"] < 1.0, rows[4])
        self.assertTrue(15 < r["summary"]["LD_max"] < 30, r["summary"])
        self.assertAlmostEqual(r["stability"]["static_margin"], 0.0, delta=0.05)  # wing alone, ref c/4 MAC
        self.assertEqual(r["analysis"], "fixed_speed")

    def test_glider_fixed_lift(self):
        plane = vlm.load_plane(os.path.join(ROOT, "examples", "glider.json"))
        r = wing.analyze(plane, range(-2, 11), wing.Conditions(mass=plane.mass))
        st = r["stability"]
        self.assertTrue(st["reference_is_cg"])
        self.assertTrue(0.05 < st["static_margin"] < 0.3, st)
        self.assertTrue(2 < st["alpha_trim"] < 9, st)
        lift = [row for row in r["rows"] if row.get("V")]
        for row in lift:  # level flight: L = m g
            q = 0.5 * 1.225 * row["V"] ** 2
            self.assertAlmostEqual(q * r["reference"]["area"] * row["CL"], plane.mass * wing.G, places=6)
        self.assertGreater(r["summary"]["power_min_W"], 0)
        json.dumps(r)  # JSON-serialisable


if __name__ == "__main__":
    unittest.main()
