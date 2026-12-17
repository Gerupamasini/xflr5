"""xflkit: xflr5-style analyses, headless, for scripts and for Claude.

2D airfoils with XFoil (xflkit.xfoil); 3D wings and planes with a vortex lattice method plus
XFoil viscous drag (xflkit.vlm, xflkit.wing; these need numpy).
"""

from .xfoil import (  # noqa: F401
    Foil,
    Polar,
    XFoilError,
    parse_foil,
    polar_summary,
    run_cp,
    run_geometry,
    run_polar,
    run_polars,
)

__version__ = "0.2.0"
