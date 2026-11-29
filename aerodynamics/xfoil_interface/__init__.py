"""XFOIL interface (step 1): airfoil specs, a cached polar database and a WingObject adapter."""
from .airfoil import AirfoilSpec
from .database import PolarDatabase
from .polars import PolarGrid, SectionPolar
from .runner import XfoilRunner, XfoilSettings, read_polar_file
from .wing_adapter import re_samples, wing_airfoils, wing_polars, wing_stations

__all__ = ["AirfoilSpec", "PolarDatabase", "PolarGrid", "SectionPolar", "XfoilRunner",
           "XfoilSettings", "read_polar_file", "re_samples", "wing_airfoils", "wing_polars",
           "wing_stations"]
