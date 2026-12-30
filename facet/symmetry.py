"""Optional crystallographic symmetry helpers backed by spglib.

The core generator only requires NumPy and ASE.  Symmetry-aware HKL reduction
and slab space-group reporting are provided through the optional ``symmetry``
extra so that users who do not need them keep a small dependency footprint.
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, List, Sequence, Tuple

import numpy as np

from .hkl import HKL, parse_hkls


class SymmetryUnavailableError(RuntimeError):
    """Raised when a symmetry-aware operation is requested without spglib."""


def _require_spglib():
    try:
        import spglib
    except ImportError as exc:
        raise SymmetryUnavailableError(
            "Symmetry-aware operations require spglib; install with "
            "`pip install 'facet[symmetry]'` or `pip install spglib`."
        ) from exc
    try:
        spglib.error.OLD_ERROR_HANDLING = False
    except AttributeError:
        pass
    return spglib


def _cell_tuple(atoms):
    positions = atoms.get_scaled_positions()
    return (
        np.asarray(atoms.cell, dtype=float),
        np.asarray(positions, dtype=float),
        np.asarray(atoms.get_atomic_numbers(), dtype=int),
    )


def _dataset_value(dataset: Any, name: str, default: Any = None) -> Any:
    if hasattr(dataset, name):
        return getattr(dataset, name)
    try:
        return dataset[name]
    except (KeyError, TypeError):
        return default


def spacegroup_summary(atoms, *, symprec: float = 1e-5) -> Dict[str, Any]:
    """Return space-group metadata for a structure using spglib.

    ``symprec`` is passed directly to spglib and is in the same length units
    as the cell (angstrom for ASE structures).
    """
    spglib = _require_spglib()
    if atoms is None or len(atoms) == 0:
        raise ValueError("Cannot determine space group of an empty structure")
    dataset = spglib.get_symmetry_dataset(_cell_tuple(atoms), symprec=symprec)
    if dataset is None:
        raise ValueError(
            "spglib could not determine a space group; try a larger symprec "
            "or check for overlapping atoms"
        )
    rotations = _dataset_value(dataset, "rotations", [])
    return {
        "international": _dataset_value(dataset, "international"),
        "number": int(_dataset_value(dataset, "number", 0)),
        "hall": _dataset_value(dataset, "hall"),
        "pointgroup": _dataset_value(dataset, "pointgroup"),
        "n_operations": int(len(rotations)),
        "symprec": float(symprec),
    }


def unique_hkls(
    atoms,
    hkls: Iterable[Sequence[int]],
    *,
    symprec: float = 1e-5,
) -> List[HKL]:
    """Reduce Miller indices to representatives under the crystal's space group.

    Two indices are equivalent when a point operation of the crystal maps one
    to the other.  Opposite surface normals are reduced as well because the
    full space-group point group is used; for polar or non-centrosymmetric
    crystals a specific termination should still be chosen explicitly (for
    example with ``--terminations``).  The first member of each orbit in the
    input order is returned, preserving the caller's sign convention.
    """
    spglib = _require_spglib()
    parsed = parse_hkls(hkls)
    if not parsed:
        return []
    symmetry = spglib.get_symmetry(_cell_tuple(atoms), symprec=symprec)
    if symmetry is None or len(symmetry.get("rotations", [])) == 0:
        raise ValueError(
            "spglib could not determine symmetry operations; try a larger symprec"
        )

    rotations = [
        np.rint(np.asarray(rotation, dtype=float)).astype(int)
        for rotation in symmetry["rotations"]
    ]
    inverses = []
    for rotation in rotations:
        determinant = int(round(np.linalg.det(rotation)))
        if determinant == 0:
            continue
        inverses.append(np.rint(np.linalg.inv(rotation)).astype(int))

    seen: set[Tuple[int, int, int]] = set()
    representatives: List[HKL] = []
    for hkl in parsed:
        vector = np.asarray(hkl, dtype=int)
        orbit = {
            tuple(int(value) for value in (vector @ inverse))
            for inverse in inverses
        }
        if orbit & seen:
            continue
        seen.update(orbit)
        representatives.append(hkl)
    return representatives


def hkl_orbits(
    atoms,
    hkls: Iterable[Sequence[int]],
    *,
    symprec: float = 1e-5,
) -> List[Dict[str, Any]]:
    """Return each unique HKL representative together with its full orbit."""
    spglib = _require_spglib()
    parsed = parse_hkls(hkls)
    if not parsed:
        return []
    symmetry = spglib.get_symmetry(_cell_tuple(atoms), symprec=symprec)
    if symmetry is None or len(symmetry.get("rotations", [])) == 0:
        raise ValueError(
            "spglib could not determine symmetry operations; try a larger symprec"
        )
    inverses = [
        np.rint(np.linalg.inv(np.asarray(rotation, dtype=float))).astype(int)
        for rotation in symmetry["rotations"]
    ]
    seen: set[Tuple[int, int, int]] = set()
    result: List[Dict[str, Any]] = []
    for hkl in parsed:
        vector = np.asarray(hkl, dtype=int)
        orbit = sorted(
            {
                tuple(int(value) for value in (vector @ inverse))
                for inverse in inverses
            }
        )
        if any(member in seen for member in orbit):
            continue
        seen.update(orbit)
        result.append(
            {
                "representative": list(hkl),
                "orbit": [list(member) for member in orbit],
            }
        )
    return result
