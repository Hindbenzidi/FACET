"""Wulff morphology construction from surface energies.

The construction delegates the geometry to ASE's cluster builder.  It is a
convenience layer for turning user-supplied, positively defined surface
energies into a finite crystal shape; it does not compute surface energies.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Optional, Sequence

from ase import Atoms

from .hkl import HKL, validate_hkl

_SUPPORTED_STRUCTURES = {"fcc", "bcc", "sc", "hcp", "graphite"}
_SUPPORTED_ROUNDING = {"closest", "above", "below"}


@dataclass(frozen=True)
class WulffResult:
    atoms: Atoms
    symbol: str
    structure: str
    surfaces: List[HKL]
    energies: List[float]
    size_requested: int
    latticeconstant: Optional[float]
    rounding: str

    @property
    def size_actual(self) -> int:
        return len(self.atoms)


def wulff_cluster(
    symbol: str,
    surfaces: Sequence[Sequence[int]],
    energies: Sequence[float],
    *,
    size: int = 1000,
    structure: str = "fcc",
    latticeconstant: Optional[float] = None,
    rounding: str = "closest",
) -> WulffResult:
    """Build an approximate Wulff crystal from explicit surface energies.

    Energies may be in any consistent positive unit (for example eV/A^2 or
    J/m^2); only their ratios affect the Wulff shape.  The caller is
    responsible for supplying surface energies for the orientations relevant
    to the material and for choosing an appropriate ``structure``.  This
    helper wraps ``ase.cluster.wulff.wulff_construction``, which supports
    cubic structures as well as HCP and graphite clusters.
    """
    if not isinstance(symbol, str) or not symbol.strip():
        raise ValueError("symbol must be a non-empty chemical symbol")
    symbol = symbol.strip()

    parsed_surfaces = [validate_hkl(surface) for surface in surfaces]
    if not parsed_surfaces:
        raise ValueError("At least one surface orientation is required")
    if len(set(parsed_surfaces)) != len(parsed_surfaces):
        raise ValueError("Duplicate surface orientations are not allowed")
    if len(energies) != len(parsed_surfaces):
        raise ValueError(
            f"Expected {len(parsed_surfaces)} energies for "
            f"{len(parsed_surfaces)} surfaces; got {len(energies)}"
        )

    numeric_energies: List[float] = []
    for surface, energy in zip(parsed_surfaces, energies):
        value = float(energy)
        if not math.isfinite(value) or value <= 0:
            raise ValueError(
                f"Surface energy for {surface} must be finite and > 0"
            )
        numeric_energies.append(value)

    if not isinstance(size, int) or isinstance(size, bool) or size < 1:
        raise ValueError("size must be an integer >= 1")
    if structure not in _SUPPORTED_STRUCTURES:
        allowed = ", ".join(sorted(_SUPPORTED_STRUCTURES))
        raise ValueError(f"Unsupported structure {structure!r}; choose from {allowed}")
    if rounding not in _SUPPORTED_ROUNDING:
        allowed = ", ".join(sorted(_SUPPORTED_ROUNDING))
        raise ValueError(f"Unsupported rounding {rounding!r}; choose from {allowed}")
    if latticeconstant is not None:
        if not math.isfinite(float(latticeconstant)) or float(latticeconstant) <= 0:
            raise ValueError("latticeconstant must be finite and > 0")
        latticeconstant = float(latticeconstant)

    from ase.cluster.wulff import wulff_construction

    atoms = wulff_construction(
        symbol,
        [tuple(hkl) for hkl in parsed_surfaces],
        numeric_energies,
        size,
        structure,
        rounding=rounding,
        latticeconstant=latticeconstant,
    )
    return WulffResult(
        atoms=atoms,
        symbol=symbol,
        structure=structure,
        surfaces=parsed_surfaces,
        energies=numeric_energies,
        size_requested=size,
        latticeconstant=latticeconstant,
        rounding=rounding,
    )
