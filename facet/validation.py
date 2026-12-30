"""Geometry, layer-stack, and polarity validation for generated slabs."""

from __future__ import annotations

import argparse
import json
import math
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence

import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list

from .symmetry import SymmetryUnavailableError, spacegroup_summary


def _formula(symbols: Sequence[str]) -> str:
    counts: Dict[str, int] = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0) + 1
    return "".join(
        f"{symbol}{counts[symbol] if counts[symbol] > 1 else ''}"
        for symbol in sorted(counts)
    )


def _detect_layers(
    atoms: Atoms, layer_tolerance: float
) -> tuple[np.ndarray, int]:
    if (
        "surface_layer" in atoms.arrays
        and len(atoms.arrays["surface_layer"]) == len(atoms)
    ):
        ids = np.asarray(atoms.arrays["surface_layer"], dtype=int)
        return ids, int(ids.max()) + 1 if len(ids) else 0

    z_values = np.asarray(atoms.positions[:, 2], dtype=float)
    order = np.argsort(z_values, kind="stable")
    ids = np.zeros(len(atoms), dtype=int)
    current = 0
    previous = float(z_values[order[0]]) if len(order) else 0.0
    for atom_index in order:
        atom_index = int(atom_index)
        z_value = float(z_values[atom_index])
        if z_value - previous > layer_tolerance:
            current += 1
        ids[atom_index] = current
        previous = z_value
    return ids, current + 1 if len(atoms) else 0


def _minimum_distance(atoms: Atoms, cutoff: float) -> Optional[float]:
    if len(atoms) < 2:
        return None
    i, j, distances = neighbor_list("ijd", atoms, cutoff=cutoff)
    values = [
        float(distance)
        for first, second, distance in zip(i, j, distances)
        if int(first) != int(second)
    ]
    if values:
        return min(values)
    # For unusually sparse cells, fall back to all-pairs MIC distances.
    if len(atoms) <= 500:
        matrix = atoms.get_all_distances(mic=True)
        values = [
            float(matrix[first, second])
            for first in range(len(atoms))
            for second in range(first + 1, len(atoms))
        ]
        if values:
            return min(values)
    return None


def assess_layer_polarity(
    atoms: Atoms,
    *,
    oxidation_states: Optional[Mapping[str, float]] = None,
    layer_ids: Optional[Sequence[int]] = None,
    layer_tolerance: float = 0.35,
    charge_tolerance: float = 1e-6,
) -> Dict[str, Any]:
    """Assess layer charge neutrality from user-supplied formal oxidation states.

    This is a formal-charge/Tasker-style screen, not a first-principles
    determination of surface polarity.  It is only reported as assessed when
    every element in the slab has a supplied formal oxidation state.
    """
    if not oxidation_states:
        return {
            "status": "unavailable",
            "reason": "no formal oxidation states supplied",
            "classification": None,
            "layers_bottom_to_top": [],
        }
    missing = sorted(
        set(atoms.get_chemical_symbols()) - set(oxidation_states)
    )
    if missing:
        return {
            "status": "unavailable",
            "reason": "missing oxidation states for: " + ", ".join(missing),
            "classification": None,
            "layers_bottom_to_top": [],
        }
    if layer_ids is None:
        ids, _ = _detect_layers(atoms, layer_tolerance)
    else:
        ids = np.asarray(layer_ids, dtype=int)

    symbols = np.asarray(atoms.get_chemical_symbols())
    layers: List[Dict[str, Any]] = []
    for layer in sorted(set(int(value) for value in ids)):
        layer_symbols = symbols[ids == layer].tolist()
        charge = float(
            sum(float(oxidation_states[symbol]) for symbol in layer_symbols)
        )
        layers.append(
            {
                "layer_index_from_bottom": int(layer) + 1,
                "formula": _formula(layer_symbols),
                "natoms": len(layer_symbols),
                "formal_charge": charge,
                "charge_neutral": abs(charge) <= charge_tolerance,
            }
        )
    polar = any(not layer["charge_neutral"] for layer in layers)
    return {
        "status": "assessed",
        "classification": "polar" if polar else "nonpolar",
        "reason": (
            "one or more atomic layers carry a non-zero formal charge"
            if polar
            else "all atomic layers are formally charge neutral"
        ),
        "charge_tolerance": charge_tolerance,
        "layers_bottom_to_top": layers,
    }


def slab_geometry_report(
    atoms: Atoms,
    *,
    min_distance: float = 0.5,
    min_vacuum: float = 5.0,
    distance_cutoff: float = 5.0,
    layer_tolerance: float = 0.35,
    symmetry_tolerance: float = 1e-5,
    oxidation_states: Optional[Mapping[str, float]] = None,
    include_symmetry: bool = True,
) -> Dict[str, Any]:
    """Return JSON-serializable geometry and consistency checks for a slab."""
    if atoms is None or len(atoms) == 0:
        raise ValueError("Cannot validate an empty structure")
    if min_distance < 0 or min_vacuum < 0:
        raise ValueError("min_distance and min_vacuum must be >= 0")
    if not math.isfinite(min_distance) or not math.isfinite(min_vacuum):
        raise ValueError("min_distance and min_vacuum must be finite")

    cell = np.asarray(atoms.cell, dtype=float)
    positions = np.asarray(atoms.positions, dtype=float)
    finite = bool(
        cell.shape == (3, 3)
        and np.isfinite(cell).all()
        and np.isfinite(positions).all()
    )
    normal = np.cross(cell[0], cell[1])
    normal_norm = float(np.linalg.norm(normal))
    volume = abs(float(np.linalg.det(cell)))
    nondegenerate = bool(normal_norm > 1e-12 and volume > 1e-8)

    area = normal_norm if nondegenerate else None
    thickness: Optional[float] = None
    height: Optional[float] = None
    vacuum: Optional[float] = None
    if finite and nondegenerate:
        unit_normal = normal / normal_norm
        projection = positions @ unit_normal
        thickness = float(projection.max() - projection.min())
        height = abs(float(np.dot(cell[2], unit_normal)))
        vacuum = float(height - thickness)

    minimum = _minimum_distance(atoms, distance_cutoff) if finite else None
    minimum_ok = None if minimum is None else bool(minimum >= min_distance)
    vacuum_ok = None if vacuum is None else bool(vacuum >= min_vacuum - 1e-9)
    geometry_ok = bool(
        finite
        and nondegenerate
        and (minimum_ok is not False)
    )

    layer_ids, n_layers = _detect_layers(atoms, layer_tolerance)
    symbols = np.asarray(atoms.get_chemical_symbols())
    layer_sequence = [
        _formula(symbols[layer_ids == layer].tolist())
        for layer in range(n_layers)
    ]
    chemistry_symmetric = layer_sequence == list(reversed(layer_sequence))

    symmetry: Dict[str, Any]
    if include_symmetry:
        try:
            symmetry = {
                "available": True,
                **spacegroup_summary(atoms, symprec=symmetry_tolerance),
            }
        except SymmetryUnavailableError as exc:
            symmetry = {"available": False, "reason": str(exc)}
        except Exception as exc:  # spglib can fail on unusual/overlapping cells
            symmetry = {"available": False, "error": str(exc)}
    else:
        symmetry = {"available": False, "reason": "not requested"}

    polarity = assess_layer_polarity(
        atoms,
        oxidation_states=oxidation_states,
        layer_ids=layer_ids,
    )
    checks = {
        "finite_geometry": finite,
        "nondegenerate_cell": nondegenerate,
        "minimum_distance": minimum_ok,
        "vacuum": vacuum_ok,
        "geometry": geometry_ok,
    }
    return {
        "formula": atoms.get_chemical_formula(),
        "natoms": len(atoms),
        "surface_area_angstrom2": area,
        "cell_height_angstrom": height,
        "atomic_thickness_angstrom": thickness,
        "vacuum_thickness_angstrom": vacuum,
        "minimum_interatomic_distance_angstrom": minimum,
        "minimum_distance_cutoff_angstrom": distance_cutoff,
        "minimum_distance_threshold_angstrom": min_distance,
        "minimum_vacuum_threshold_angstrom": min_vacuum,
        "layer_count": n_layers,
        "layer_sequence_bottom_to_top": layer_sequence,
        "chemical_top_bottom_symmetric": chemistry_symmetric,
        "polarity": polarity,
        "symmetry": symmetry,
        "checks": checks,
        "ok": bool(geometry_ok and (vacuum_ok is not False)),
    }


def parse_oxidation_states(entries: Sequence[str]) -> Dict[str, float]:
    states: Dict[str, float] = {}
    for entry in entries:
        if "=" not in entry:
            raise ValueError(
                f"Invalid oxidation state {entry!r}; expected ELEMENT=VALENCE"
            )
        element, raw = entry.split("=", 1)
        element = element.strip()
        if not element or not element[0].isalpha():
            raise ValueError(f"Invalid element in oxidation state: {entry!r}")
        try:
            value = float(raw)
        except ValueError as exc:
            raise ValueError(f"Invalid oxidation state value: {entry!r}") from exc
        if not math.isfinite(value):
            raise ValueError(f"Oxidation state must be finite: {entry!r}")
        states[element] = value
    return states


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="facet-validate",
        description=(
            "Validate slab geometry, vacuum, minimum interatomic distance, "
            "layer symmetry, optional formal-charge polarity, and space group."
        ),
    )
    parser.add_argument("structure", help="Slab structure (POSCAR, CONTCAR, CIF, etc.)")
    parser.add_argument("--min-distance", type=float, default=0.5)
    parser.add_argument("--min-vacuum", type=float, default=5.0)
    parser.add_argument("--distance-cutoff", type=float, default=5.0)
    parser.add_argument("--layer-tolerance", type=float, default=0.35)
    parser.add_argument("--symmetry-tolerance", type=float, default=1e-5)
    parser.add_argument(
        "--oxidation-state",
        action="append",
        default=[],
        metavar="EL=VALENCE",
        help="Formal oxidation state for layer polarity screening (repeatable)",
    )
    parser.add_argument("--json", action="store_true", dest="json_output")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        from .core import read_bulk

        atoms = read_bulk(args.structure)
        report = slab_geometry_report(
            atoms,
            min_distance=args.min_distance,
            min_vacuum=args.min_vacuum,
            distance_cutoff=args.distance_cutoff,
            layer_tolerance=args.layer_tolerance,
            symmetry_tolerance=args.symmetry_tolerance,
            oxidation_states=parse_oxidation_states(args.oxidation_state),
        )
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if args.json_output:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(f"Structure : {args.structure}")
        print(f"Formula   : {report['formula']} ({report['natoms']} atoms)")
        print(f"Thickness : {report['atomic_thickness_angstrom']:.3f} A")
        print(f"Vacuum    : {report['vacuum_thickness_angstrom']:.3f} A")
        minimum = report["minimum_interatomic_distance_angstrom"]
        print(
            "Min dist  : "
            + ("unknown" if minimum is None else f"{minimum:.3f} A")
        )
        print(f"Layers    : {report['layer_sequence_bottom_to_top']}")
        print(
            "Chem sym  : "
            f"{'yes' if report['chemical_top_bottom_symmetric'] else 'no'}"
        )
        polarity = report["polarity"]
        if polarity["status"] == "assessed":
            print(f"Polarity  : {polarity['classification']}")
        else:
            print(f"Polarity  : unavailable ({polarity['reason']})")
        print(f"Checks    : {report['checks']}")
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
