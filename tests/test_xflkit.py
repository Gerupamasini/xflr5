"""Tests for xflkit. Run: python3 -m unittest discover -s tests -v

Parser tests need nothing; the solver tests are skipped when xfoil or Xvfb is missing.
"""

import math
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from xflkit import xfoil  # noqa: E402
from xflkit.xfoil import XFoilError, parse_foil, parse_polar_file  # noqa: E402

SAMPLE_POLAR = """\
       XFOIL         Version 6.99

 Calculated polar for: NACA 2412

 1 1 Reynolds number fixed          Mach number fixed

 xtrf =   1.000 (top)        1.000 (bottom)
 Mach =   0.000     Re =     0.500 e 6     Ncrit =   9.000  9.000

   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr  Top_Itr  Bot_Itr
  ------ -------- --------- --------- -------- -------- -------- -------- --------
   0.000   0.2290   0.00630   0.00109  -0.0499   0.7306   0.8535  18.7687 150.0687
   1.000   0.3444   0.00665   0.00122  -0.0491   0.6619   0.9649  22.9539 156.8647
   0.000   0.9999   0.00630   0.00109  -0.0499   0.7306   0.8535  18.7687 150.0687
  -1.000   0.1288   0.00668   0.00103  -0.0537   0.7948   0.6524  14.8538 138.2433
"""

HAVE_SOLVER = bool(shutil.which(xfoil.XFOIL_BIN)) and bool(shutil.which("Xvfb") or os.environ.get("DISPLAY"))


class ParseTests(unittest.TestCase):
    def test_polar_file(self):
        name, rows = parse_polar_file(SAMPLE_POLAR)
        self.assertEqual(name, "NACA 2412")
        self.assertEqual([r["alpha"] for r in rows], [-1.0, 0.0, 1.0])  # sorted, duplicate 0 dropped
        self.assertEqual(rows[1]["CL"], 0.2290)  # first occurrence kept
        self.assertAlmostEqual(rows[2]["CL/CD"], 0.3444 / 0.00665)
        self.assertNotIn("Top_Itr", rows[0])

    def test_empty_polar_file(self):
        self.assertEqual(parse_polar_file("nothing here"), ("", []))

    def test_parse_foil(self):
        for spec in ("naca2412", "NACA 2412", "naca-23012", "2412"):
            self.assertEqual(parse_foil(spec).kind, "naca")
        self.assertEqual(parse_foil("NACA 23012").value, "23012")
        with self.assertRaises(XFoilError):
            parse_foil("no_such_file.dat")
        f = parse_foil("0012").with_flap(0.7, 5)
        self.assertEqual(f.flap, (0.7, 5.0))
        self.assertEqual(f.label, "NACA 0012 flap +5 deg at x/c 0.7")
        self.assertIsNone(parse_foil("0012").flap)
        with self.assertRaises(XFoilError):
            parse_foil("0012").with_flap(1.2, 5)

    def test_sweep_from_zero(self):
        self.assertEqual(
            xfoil._sweep_commands("alpha", -4, 10, 0.5), ["aseq 0 10 0.5", "init", "aseq 0 -4 -0.5"]
        )
        self.assertEqual(xfoil._sweep_commands("alpha", 2, 8, 1), ["aseq 2 8 1"])
        self.assertEqual(xfoil._sweep_commands("alpha", -8, -2, 1), ["aseq -2 -8 -1"])
        self.assertEqual(xfoil._sweep_commands("cl", 0.5, 0.5, 0.1), ["cl 0.5"])
        self.assertEqual(xfoil._frange_count(-4, 14, 0.5), 37)

    def test_stage_adds_name_line(self):
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, "plain.dat")
            with open(src, "w") as f:
                f.write("1.0 0.0\n0.5 0.05\n0.0 0.0\n0.5 -0.05\n1.0 0.0\n")
            xfoil._stage_foil_file(src, d)
            with open(os.path.join(d, "foil.dat")) as f:
                self.assertEqual(f.readline().strip(), "plain")

    def test_stage_converts_lednicer(self):
        # Lednicer: counts line, then upper LE->TE and lower LE->TE, blank-line separated
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, "led.dat")
            with open(src, "w") as f:
                f.write("LED FOIL\n 3.0 3.0\n\n0.0 0.0\n0.5 0.06\n1.0 0.0\n\n0.0 0.0\n0.5 -0.04\n1.0 0.0\n")
            xfoil._stage_foil_file(src, d)
            with open(os.path.join(d, "foil.dat")) as f:
                lines = f.read().split("\n")
        self.assertEqual(lines[0], "LED FOIL")
        pts = [tuple(map(float, ln.split())) for ln in lines[1:] if ln.strip()]
        self.assertEqual(pts, [(1.0, 0.0), (0.5, 0.06), (0.0, 0.0), (0.5, -0.04), (1.0, 0.0)])

    def test_stage_rejects_short_lednicer(self):
        with tempfile.TemporaryDirectory() as d:
            src = os.path.join(d, "bad.dat")
            with open(src, "w") as f:
                f.write("BAD\n 5.0 5.0\n0.0 0.0\n1.0 0.0\n")
            with self.assertRaises(XFoilError):
                xfoil._stage_foil_file(src, d)

    def test_summary(self):
        rows = [{"alpha": a, "CL": 0.1 * (a + 2), "CD": 0.01, "CM": -0.05} for a in range(-4, 7)]
        for r in rows:
            r["CL/CD"] = r["CL"] / r["CD"]
        s = xfoil.polar_summary(rows)
        self.assertAlmostEqual(s["CL_alpha_per_deg"], 0.1)
        self.assertAlmostEqual(s["alpha_zero_lift"], -2.0)
        self.assertTrue(s["CL_max_at_range_end"])


@unittest.skipUnless(HAVE_SOLVER, "xfoil / Xvfb not installed (run scripts/setup.sh)")
class SolverTests(unittest.TestCase):
    def test_symmetric_foil(self):
        p = xfoil.run_polar(parse_foil("0012"), 1e6, alpha=(-2, 2, 1))
        self.assertEqual(len(p.rows), 5)
        zero = next(r for r in p.rows if r["alpha"] == 0)
        self.assertAlmostEqual(zero["CL"], 0.0, places=3)
        self.assertAlmostEqual(zero["CM"], 0.0, places=3)

    def test_flap_deflection(self):
        # inviscid, 25% chord flap down 5 deg: thin-airfoil theory gives dCl = 2 pi tau delta = 0.33,
        # thickness adds a little
        p = xfoil.run_polar(parse_foil("0012").with_flap(0.75, 5), 0, alpha=(0, 0, 1))
        self.assertTrue(p.foil.endswith("flap +5 deg at x/c 0.75"), p.foil)
        self.assertTrue(0.30 < p.rows[0]["CL"] < 0.42, p.rows)
        self.assertLess(p.rows[0]["CM"], -0.03)

    def test_cambered_foil_lift_curve(self):
        p = xfoil.run_polar(parse_foil("2412"), 1e6, alpha=(-4, 8, 1))
        s = p.summary()
        self.assertTrue(-2.8 < s["alpha_zero_lift"] < -1.6, s)  # thin-airfoil theory: about -2.1 deg
        self.assertTrue(5.5 < s["CL_alpha_per_rad"] < 7.5, s)  # 2*pi = 6.28
        self.assertTrue(s["CM_at_zero_lift"] < 0)

    def test_dat_file_matches_naca(self):
        foil = parse_foil("4412")
        geo = xfoil.run_geometry(foil)
        self.assertAlmostEqual(geo.max_thickness, 0.12, places=3)
        self.assertAlmostEqual(geo.max_camber, 0.04, places=3)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "n4412.dat")
            with open(path, "w") as f:
                f.write(geo.to_dat())
            a = xfoil.run_polar(foil, 5e5, alpha=(4, 4, 1)).rows[0]
            b = xfoil.run_polar(parse_foil(path), 5e5, alpha=(4, 4, 1)).rows[0]
        self.assertAlmostEqual(a["CL"], b["CL"], delta=0.01)

    def test_lednicer_file_loads(self):
        geo = xfoil.run_geometry(parse_foil("4412"))
        pts = list(zip(geo.x, geo.y))
        le = min(range(len(pts)), key=lambda i: pts[i][0])
        upper, lower = pts[: le + 1][::-1], pts[le:]
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "n4412_lednicer.dat")
            with open(path, "w") as f:
                f.write(f"NACA 4412 LEDNICER\n{len(upper)}.0 {len(lower)}.0\n\n")
                f.write("".join(f"{x:.6f} {y:.6f}\n" for x, y in upper) + "\n")
                f.write("".join(f"{x:.6f} {y:.6f}\n" for x, y in lower))
            led = xfoil.run_geometry(parse_foil(path))
        self.assertAlmostEqual(led.max_thickness, 0.12, places=3)
        self.assertAlmostEqual(led.max_camber, 0.04, places=3)

    def test_multi_reynolds_drag_falls_with_re(self):
        ps = xfoil.run_polars(parse_foil("2412"), [2e5, 1e6], alpha=(2, 2, 1))
        self.assertGreater(ps[0].rows[0]["CD"], ps[1].rows[0]["CD"])

    def test_cp(self):
        r = xfoil.run_cp(parse_foil("2412"), 5.0, 5e5)
        self.assertTrue(r.converged)
        self.assertGreater(len(r.x), 100)
        self.assertLess(min(r.cp), -1.0)  # suction peak
        self.assertFalse(any(math.isnan(c) for c in r.cp))

    def test_bad_designation(self):
        with self.assertRaises(XFoilError):
            xfoil.run_polar(parse_foil("99999"), 1e5, alpha=(0, 1, 1))


if __name__ == "__main__":
    unittest.main()
