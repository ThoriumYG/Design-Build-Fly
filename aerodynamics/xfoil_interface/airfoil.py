"""
Airfoil definition passed to XFOIL: NACA 4-digit sections only.

An AirfoilSpec is the *only* geometry XFOIL needs. Planform data (chord, twist,
span position) never goes to XFOIL; chord only enters through the Reynolds
number, which the database handles. XFOIL generates NACA 4-digit sections
internally, so no coordinate file is necessary to be written.
"""
from __future__ import annotations

import hashlib


class AirfoilSpec:
    """NACA 4-digit airfoil with a stable hash `key` for caching."""

    def __init__(self, naca: str):
        self.naca = naca
        self.name = f"NACA {naca}"
        # same key scheme as before, so existing disk caches stay valid
        self.key = hashlib.sha1(f"naca:{naca}".encode()).hexdigest()[:16]

    @classmethod
    def from_naca(cls, code: str | int | "AirfoilSpec") -> "AirfoilSpec":
        """Accepts 2412, 12 (-> 0012), '2412', 'NACA 2412' or an AirfoilSpec."""
        if isinstance(code, AirfoilSpec):
            return code
        digits = f"{code:04d}" if isinstance(code, int) else \
            "".join(ch for ch in str(code) if ch.isdigit())
        if len(digits) != 4:
            raise ValueError(f"NACA code must have 4 digits, got {code!r}")
        return cls(digits)

    def xfoil_load_commands(self) -> list[str]:
        """Commands that put this airfoil into XFOIL's buffer."""
        return [f"NACA {self.naca}"]

    def __repr__(self):
        return f"AirfoilSpec({self.name!r}, key={self.key})"

    def __eq__(self, other):
        return isinstance(other, AirfoilSpec) and other.key == self.key

    def __hash__(self):
        return hash(self.key)
