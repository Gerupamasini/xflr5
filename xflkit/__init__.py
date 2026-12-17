"""xflkit: run xflr5-style airfoil analyses (XFoil engine) headlessly, for scripts and for Claude."""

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

__version__ = "0.1.0"
