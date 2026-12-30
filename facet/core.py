#!/usr/bin/env python3
"""Core slab generation, validation, reporting, and atomic output handling."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import tempfile
import uuid
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import ase
import numpy as np
from ase import Atoms
from ase.build import surface
from ase.constraints import FixAtoms
from ase.io import read
from ase.io import write as ase_write

from . import __version__
from .hkl import (
    HKL,
    format_hkl,
    hkl_label,
    parse_hkls,
)
from .validation import slab_geometry_report

Progress = Callable[[str], None]


def _noop_progress(_: str) -> None:
    return None


class SlabError(Exception):
    """Base class for user-facing slab generation errors."""


class ConfigError(SlabError):
    """Invalid generator configuration."""


class InputStructureError(SlabError):
    """Input structure is missing or unusable."""


class OutputExistsError(SlabError):
    """Output directory already exists and is not empty."""


@dataclass(frozen=True)
class GenerateConfig:
    layers: int = 4
    vacuum: float = 15.0
    supercell_a: int = 1
    supercell_b: int = 1
    relax_top_layers: int = 2
    layer_tolerance: float = 0.35
    max_ase_repeats: int = 8
    terminations: bool = False
    write_cif: bool = False
    thickness: Optional[float] = None
    stoichiometric_only: bool = False
    chemical_symmetric_only: bool = False
    stoichiometry_tolerance: float = 1e-6
    min_distance: float = 0.5
    min_vacuum: float = 5.0
    oxidation_states: Dict[str, float] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.validate()

    def validate(self) -> None:
        if self.layers < 1:
            raise ConfigError("--layers must be >= 1")
        if not math.isfinite(self.vacuum) or self.vacuum <= 0:
            raise ConfigError("--vacuum must be a finite value > 0")
        if self.supercell_a < 1 or self.supercell_b < 1:
            raise ConfigError("supercell values must be >= 1")
        if self.relax_top_layers < 0:
            raise ConfigError("--relax-top-layers must be >= 0")
        if not math.isfinite(self.layer_tolerance) or self.layer_tolerance <= 0:
            raise ConfigError("--layer-tolerance must be a finite value > 0")
        if self.thickness is not None:
            if not math.isfinite(self.thickness) or self.thickness <= 0:
                raise ConfigError("--thickness must be a finite value > 0")
        if (
            not math.isfinite(self.stoichiometry_tolerance)
            or self.stoichiometry_tolerance < 0
        ):
            raise ConfigError(
                "--stoichiometry-tolerance must be a finite value >= 0"
            )
        if self.max_ase_repeats < 1:
            raise ConfigError("--max-ase-repeats must be >= 1")
        if not math.isfinite(self.min_distance) or self.min_distance < 0:
            raise ConfigError("--min-distance must be a finite value >= 0")
        if not math.isfinite(self.min_vacuum) or self.min_vacuum < 0:
            raise ConfigError("--min-vacuum must be a finite value >= 0")
        states: Dict[str, float] = {}
        for element, value in dict(self.oxidation_states or {}).items():
            symbol = str(element).strip()
            if not symbol:
                raise ConfigError("Oxidation-state element symbols cannot be empty")
            try:
                number = float(value)
            except (TypeError, ValueError) as exc:
                raise ConfigError(
                    f"Oxidation state for {symbol} must be numeric"
                ) from exc
            if not math.isfinite(number):
                raise ConfigError(
                    f"Oxidation state for {symbol} must be finite"
                )
            states[symbol] = number
        object.__setattr__(self, "oxidation_states", states)


@dataclass
class GenerationResult:
    records: List[Dict[str, Any]]
    failures: List[Dict[str, Any]]
    output_dir: Path
    manifest: Dict[str, Any]
    dry_run: bool
    committed: bool

    @property
    def ok(self) -> bool:
        return not self.failures


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate_bulk(atoms: Atoms, source: Optional[Path] = None) -> Atoms:
    """Validate that a structure can be used as a 3D bulk starting cell."""
    label = str(source) if source is not None else "input structure"
    if atoms is None or len(atoms) == 0:
        raise InputStructureError(f"{label} contains no atoms")

    try:
        cell = np.asarray(atoms.cell, dtype=float)
        positions = np.asarray(atoms.positions, dtype=float)
    except Exception as exc:
        raise InputStructureError(f"{label} has an invalid cell or positions") from exc

    if cell.shape != (3, 3) or not np.isfinite(cell).all():
        raise InputStructureError(f"{label} has a non-finite or malformed cell")
    if not np.isfinite(positions).all():
        raise InputStructureError(f"{label} has non-finite atomic positions")
    volume = abs(float(np.linalg.det(cell)))
    if not math.isfinite(volume) or volume <= 1e-8:
        raise InputStructureError(
            f"{label} must have a 3D periodic cell with nonzero volume "
            f"(found volume {volume:.3e} A^3)"
        )
    return atoms


def read_bulk(path: str | Path) -> Atoms:
    """Read and validate a bulk structure with ASE."""
    input_path = Path(path).expanduser().resolve()
    if not input_path.exists():
        raise InputStructureError(f"Input file not found: {input_path}")
    if not input_path.is_file():
        raise InputStructureError(f"Input path is not a file: {input_path}")
    try:
        atoms = read(str(input_path))
    except Exception as exc:
        raise InputStructureError(
            f"Could not read structure from {input_path}: {exc}"
        ) from exc
    return validate_bulk(atoms, source=input_path)


def inspect_structure(path: str | Path) -> Dict[str, Any]:
    """Return a JSON-serializable summary of a bulk structure."""
    input_path = Path(path).expanduser().resolve()
    atoms = read_bulk(input_path)
    symbols = atoms.get_chemical_symbols()
    counts = Counter(symbols)
    cellpar = atoms.cell.cellpar()
    return {
        "path": str(input_path),
        "formula": atoms.get_chemical_formula(),
        "natoms": len(atoms),
        "composition": dict(sorted(counts.items())),
        "elements": sorted(counts),
        "cell_angstrom": [[float(value) for value in row] for row in atoms.cell],
        "cell_lengths_angstrom": [float(value) for value in cellpar[:3]],
        "cell_angles_degrees": [float(value) for value in cellpar[3:]],
        "volume_angstrom3": float(atoms.get_volume()),
        "pbc": [bool(value) for value in atoms.pbc],
    }


def surface_area(atoms: Atoms) -> float:
    return float(
        np.linalg.norm(
            np.cross(np.array(atoms.cell[0]), np.array(atoms.cell[1]))
        )
    )


def composition_is_stoichiometric(
    slab: Atoms, bulk: Atoms, tolerance: float = 1e-6
) -> bool:
    """Return whether slab element fractions match the bulk within tolerance."""
    slab_counts = Counter(slab.get_chemical_symbols())
    bulk_counts = Counter(bulk.get_chemical_symbols())
    slab_total = sum(slab_counts.values())
    bulk_total = sum(bulk_counts.values())
    if slab_total == 0 or bulk_total == 0:
        return False
    for element in set(slab_counts) | set(bulk_counts):
        slab_fraction = slab_counts.get(element, 0) / slab_total
        bulk_fraction = bulk_counts.get(element, 0) / bulk_total
        if abs(slab_fraction - bulk_fraction) > tolerance:
            return False
    return True


def chemical_sequence_symmetric(stack_key: Sequence[str]) -> bool:
    """Return whether a bottom-to-top layer-formula sequence is palindromic."""
    values = tuple(stack_key)
    return values == values[::-1]


def formula_from_symbols(symbols: Sequence[str]) -> str:
    counts: Dict[str, int] = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0) + 1
    return "".join(
        f"{symbol}{counts[symbol] if counts[symbol] > 1 else ''}"
        for symbol in sorted(counts)
    )


def detect_atomic_layers(
    atoms: Atoms, tolerance: float
) -> Tuple[np.ndarray, int]:
    z_values = np.array(atoms.positions[:, 2], dtype=float)
    order = np.argsort(z_values)
    layer_ids = np.zeros(len(atoms), dtype=int)
    current_layer = 0
    previous_z = float(z_values[order[0]]) if len(order) else 0.0

    for atom_index in order:
        atom_index = int(atom_index)
        z_value = float(z_values[atom_index])
        if z_value - previous_z > tolerance:
            current_layer += 1
        layer_ids[atom_index] = current_layer
        previous_z = z_value

    return layer_ids, current_layer + 1 if len(atoms) else 0


def layer_formula_key(
    candidate: Atoms,
    layer_ids: np.ndarray,
    start_layer: int,
    requested_layers: int,
) -> Tuple[str, ...]:
    symbols = np.array(candidate.get_chemical_symbols())
    key = []
    for layer in range(start_layer, start_layer + requested_layers):
        layer_symbols = symbols[layer_ids == layer].tolist()
        key.append(formula_from_symbols(layer_symbols))
    return tuple(key)


def slice_layer_window(
    candidate: Atoms,
    layer_ids: np.ndarray,
    start_layer: int,
    requested_layers: int,
) -> Atoms:
    keep_layers = set(range(start_layer, start_layer + requested_layers))
    keep_indices = [
        index
        for index, layer_id in enumerate(layer_ids)
        if int(layer_id) in keep_layers
    ]
    slab = candidate[keep_indices]
    kept_layer_ids = np.array(
        [layer_ids[index] for index in keep_indices], dtype=int
    )
    layer_order = {
        old_layer: new_layer
        for new_layer, old_layer in enumerate(sorted(set(kept_layer_ids.tolist())))
    }
    slab.new_array(
        "surface_layer",
        np.array(
            [layer_order[int(layer_id)] for layer_id in kept_layer_ids], dtype=int
        ),
    )
    return slab


def _layer_window_thickness(
    candidate: Atoms,
    layer_ids: np.ndarray,
    start_layer: int,
    count: int,
) -> float:
    keep_layers = set(range(start_layer, start_layer + count))
    indices = [
        index
        for index, layer_id in enumerate(layer_ids)
        if int(layer_id) in keep_layers
    ]
    if not indices:
        return 0.0
    z_values = np.asarray(candidate.positions[indices, 2], dtype=float)
    return float(z_values.max() - z_values.min())


def _required_layer_count(
    candidate: Atoms,
    layer_ids: np.ndarray,
    start_layer: int,
    n_layers: int,
    min_layers: int,
    min_thickness: Optional[float],
) -> Optional[int]:
    available = n_layers - start_layer
    if available < min_layers:
        return None
    if min_thickness is None:
        return min_layers
    for count in range(min_layers, available + 1):
        thickness = _layer_window_thickness(
            candidate, layer_ids, start_layer, count
        )
        if thickness >= min_thickness - 1e-9:
            return count
    return None


def _build_temporary_slab(
    bulk_atoms: Atoms,
    hkl: HKL,
    temporary_repeats: int,
    tolerance: float,
) -> Tuple[Atoms, np.ndarray, int]:
    candidate = surface(
        bulk_atoms,
        hkl,
        layers=temporary_repeats,
        vacuum=None,
        periodic=False,
    )
    layer_ids, n_layers = detect_atomic_layers(candidate, tolerance)
    return candidate, layer_ids, n_layers


def build_real_layer_slab(
    bulk_atoms: Atoms,
    hkl: HKL,
    requested_layers: int,
    tolerance: float,
    max_repeats: int,
    min_thickness: Optional[float] = None,
) -> Tuple[Atoms, int, int]:
    last_count = 0
    for temporary_repeats in range(1, max_repeats + 1):
        candidate, layer_ids, n_layers = _build_temporary_slab(
            bulk_atoms, hkl, temporary_repeats, tolerance
        )
        last_count = n_layers
        if n_layers < requested_layers:
            continue
        count = _required_layer_count(
            candidate,
            layer_ids,
            0,
            n_layers,
            requested_layers,
            min_thickness,
        )
        if count is None:
            continue
        slab = slice_layer_window(candidate, layer_ids, 0, count)
        return slab, n_layers, temporary_repeats

    if min_thickness is not None:
        raise SlabError(
            f"could not reach thickness {min_thickness:.3f} A for "
            f"{format_hkl(hkl)} after {max_repeats} temporary ASE repeat(s); "
            "increase --max-ase-repeats or reduce --thickness"
        )
    raise SlabError(
        f"only found {last_count} atomic layer(s) for {format_hkl(hkl)} "
        f"after {max_repeats} temporary ASE repeat(s); "
        "increase --max-ase-repeats or --layer-tolerance"
    )


def build_termination_slabs(
    bulk_atoms: Atoms,
    hkl: HKL,
    requested_layers: int,
    tolerance: float,
    max_repeats: int,
    min_thickness: Optional[float] = None,
) -> Tuple[List[Dict[str, Any]], int, int]:
    last_count = 0
    for temporary_repeats in range(1, max_repeats + 1):
        candidate, layer_ids, n_layers = _build_temporary_slab(
            bulk_atoms, hkl, temporary_repeats, tolerance
        )
        last_count = n_layers
        if n_layers < requested_layers:
            continue

        slabs: List[Dict[str, Any]] = []
        seen: set[Tuple[str, ...]] = set()
        max_start = n_layers - requested_layers
        for start_layer in range(max_start + 1):
            count = _required_layer_count(
                candidate,
                layer_ids,
                start_layer,
                n_layers,
                requested_layers,
                min_thickness,
            )
            if count is None:
                continue
            key = layer_formula_key(candidate, layer_ids, start_layer, count)
            if key in seen:
                continue
            seen.add(key)
            slabs.append(
                {
                    "start_layer": start_layer,
                    "stack_key": key,
                    "layers_used": count,
                    "slab": slice_layer_window(
                        candidate, layer_ids, start_layer, count
                    ),
                }
            )

        if min_thickness is not None and not slabs:
            continue
        return slabs, n_layers, temporary_repeats

    if min_thickness is not None:
        raise SlabError(
            f"could not reach thickness {min_thickness:.3f} A for "
            f"{format_hkl(hkl)} after {max_repeats} temporary ASE repeat(s); "
            "increase --max-ase-repeats or reduce --thickness"
        )
    raise SlabError(
        f"only found {last_count} atomic layer(s) for {format_hkl(hkl)} "
        f"after {max_repeats} temporary ASE repeat(s); "
        "increase --max-ase-repeats or --layer-tolerance"
    )


def apply_top_layer_constraints(
    atoms: Atoms, layers: int, relax_top_layers: int
) -> Dict[str, Any]:
    layer_ids = np.array(atoms.arrays["surface_layer"], dtype=int)
    relaxed_layers = min(relax_top_layers, layers)
    fixed_layers = max(layers - relaxed_layers, 0)
    relaxed_start = layers - relaxed_layers

    fixed_mask = layer_ids < relaxed_start
    if np.any(fixed_mask):
        atoms.set_constraint(FixAtoms(mask=fixed_mask.tolist()))
    else:
        atoms.set_constraint()

    symbols = np.array(atoms.get_chemical_symbols())
    positions = atoms.positions
    layer_table = []
    for layer in range(layers):
        indices = np.where(layer_ids == layer)[0]
        layer_symbols = symbols[indices].tolist()
        z_values = positions[indices, 2]
        layer_table.append(
            {
                "layer_index_from_bottom": layer + 1,
                "layer_index_from_top": layers - layer,
                "natoms": int(len(indices)),
                "formula": formula_from_symbols(layer_symbols),
                "z_min_angstrom": float(np.min(z_values)),
                "z_max_angstrom": float(np.max(z_values)),
                "relaxation": (
                    "relaxed" if layer >= relaxed_start else "fixed"
                ),
            }
        )

    return {
        "n_layers": layers,
        "fixed_layers": fixed_layers,
        "relaxed_layers": relaxed_layers,
        "rule": f"top {relaxed_layers} layer(s) relaxed; all deeper layers fixed",
        "layers_bottom_to_top": layer_table,
    }


def finish_and_write_slab(
    atoms: Atoms,
    hkl: HKL,
    *,
    write_dir: Optional[Path],
    relative_dir: Path,
    config: GenerateConfig,
    output_dir: Path,
    input_path: Optional[Path],
    input_sha256: Optional[str],
    termination_index: int,
    termination_start_layer: int,
    detected_layers: int,
    temporary_repeats: int,
    stack_key: Tuple[str, ...] = (),
    layers_used: Optional[int] = None,
    progress: Progress = _noop_progress,
) -> Dict[str, Any]:
    effective_layers = layers_used if layers_used is not None else config.layers
    if config.supercell_a > 1 or config.supercell_b > 1:
        atoms = atoms.repeat((config.supercell_a, config.supercell_b, 1))

    atoms.wrap()
    atoms.center(vacuum=config.vacuum / 2.0, axis=2)
    layer_info = apply_top_layer_constraints(
        atoms, effective_layers, config.relax_top_layers
    )
    geometry = slab_geometry_report(
        atoms,
        min_distance=config.min_distance,
        min_vacuum=config.min_vacuum,
        layer_tolerance=config.layer_tolerance,
        oxidation_states=config.oxidation_states,
    )
    if not geometry["checks"]["geometry"]:
        raise SlabError(
            f"Generated slab {relative_dir.as_posix()} failed geometry "
            f"validation: {geometry['checks']}"
        )

    if write_dir is not None:
        write_dir.mkdir(parents=True, exist_ok=True)

    poscar_rel = relative_dir / "POSCAR"
    cif_rel = relative_dir / "slab.cif" if config.write_cif else None

    if write_dir is not None:
        ase_write(
            str(write_dir / "POSCAR"),
            atoms,
            format="vasp",
            direct=True,
            sort=True,
            vasp5=True,
        )
        if config.write_cif:
            ase_write(str(write_dir / "slab.cif"), atoms)

    summary: Dict[str, Any] = {
        "facet_version": __version__,
        "ase_version": ase.__version__,
        "input_path": str(input_path) if input_path is not None else None,
        "input_sha256": input_sha256,
        "hkl": list(hkl),
        "hkl_label": hkl_label(hkl),
        "hkl_readable": format_hkl(hkl),
        "termination_index": termination_index,
        "termination_start_layer": termination_start_layer,
        "termination_stack_bottom_to_top": list(stack_key),
        "termination_key": " | ".join(stack_key) if stack_key else None,
        "detected_atomic_layers_in_temporary_slab": detected_layers,
        "temporary_ase_repeats": temporary_repeats,
        "folder": relative_dir.as_posix(),
        "poscar": poscar_rel.as_posix(),
        "formula": atoms.get_chemical_formula(),
        "natoms": len(atoms),
        "surface_area_angstrom2": surface_area(atoms),
        "cell_lengths_angstrom": [float(value) for value in atoms.cell.lengths()],
        "cell_matrix_angstrom": [
            [float(value) for value in row] for row in atoms.cell
        ],
        "pbc": [bool(value) for value in atoms.pbc],
        "layers_requested": config.layers,
        "layers_used": effective_layers,
        "thickness_requested_angstrom": config.thickness,
        "vacuum_requested_angstrom": config.vacuum,
        "vacuum_total_angstrom": config.vacuum,
        "supercell_a": config.supercell_a,
        "supercell_b": config.supercell_b,
        "relax_top_layers_requested": config.relax_top_layers,
        "selective_dynamics": layer_info,
        "geometry": geometry,
    }
    if cif_rel is not None:
        summary["cif"] = cif_rel.as_posix()

    if write_dir is not None:
        with (write_dir / "summary.json").open("w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2)
            handle.write("\n")

    progress(
        f"  slab {relative_dir.as_posix()}: {len(atoms)} atoms, "
        f"{layer_info['relaxed_layers']} moving / "
        f"{layer_info['fixed_layers']} fixed layer(s)"
    )
    return summary


def generate_one_surface(
    bulk_atoms: Atoms,
    hkl: HKL,
    *,
    write_root: Optional[Path],
    output_dir: Path,
    config: GenerateConfig,
    input_path: Optional[Path],
    input_sha256: Optional[str],
    progress: Progress = _noop_progress,
) -> List[Dict[str, Any]]:
    hkl_rel = Path(hkl_label(hkl))
    progress(f"Generating {format_hkl(hkl)} ({config.layers} layers)")

    if config.terminations:
        termination_slabs, detected_layers, temporary_repeats = (
            build_termination_slabs(
                bulk_atoms,
                hkl,
                requested_layers=config.layers,
                tolerance=config.layer_tolerance,
                max_repeats=config.max_ase_repeats,
                min_thickness=config.thickness,
            )
        )
        if config.stoichiometric_only:
            termination_slabs = [
                payload
                for payload in termination_slabs
                if composition_is_stoichiometric(
                    payload["slab"],
                    bulk_atoms,
                    config.stoichiometry_tolerance,
                )
            ]
        if config.chemical_symmetric_only:
            termination_slabs = [
                payload
                for payload in termination_slabs
                if chemical_sequence_symmetric(payload["stack_key"])
            ]
        if not termination_slabs:
            raise SlabError(
                "No termination candidates satisfy the requested filters"
            )
        progress(
            f"  found {len(termination_slabs)} unique termination candidate(s)"
        )
        records: List[Dict[str, Any]] = []
        for index, payload in enumerate(termination_slabs, start=1):
            relative_dir = hkl_rel / f"term_{index:02d}"
            write_dir = (
                write_root / relative_dir if write_root is not None else None
            )
            records.append(
                finish_and_write_slab(
                    payload["slab"],
                    hkl,
                    write_dir=write_dir,
                    relative_dir=relative_dir,
                    config=config,
                    output_dir=output_dir,
                    input_path=input_path,
                    input_sha256=input_sha256,
                    termination_index=index,
                    termination_start_layer=payload["start_layer"],
                    detected_layers=detected_layers,
                    temporary_repeats=temporary_repeats,
                    stack_key=payload["stack_key"],
                    layers_used=payload["layers_used"],
                    progress=progress,
                )
            )
        return records

    atoms, detected_layers, temporary_repeats = build_real_layer_slab(
        bulk_atoms,
        hkl,
        requested_layers=config.layers,
        tolerance=config.layer_tolerance,
        max_repeats=config.max_ase_repeats,
        min_thickness=config.thickness,
    )
    layers_used = int(np.asarray(atoms.arrays["surface_layer"]).max()) + 1
    if config.stoichiometric_only and not composition_is_stoichiometric(
        atoms, bulk_atoms, config.stoichiometry_tolerance
    ):
        raise SlabError(
            f"Slab for {format_hkl(hkl)} is not stoichiometric relative to bulk"
        )
    if config.chemical_symmetric_only:
        symbols = np.asarray(atoms.get_chemical_symbols())
        layer_ids = np.asarray(atoms.arrays["surface_layer"], dtype=int)
        stack = tuple(
            formula_from_symbols(symbols[layer_ids == layer].tolist())
            for layer in range(layers_used)
        )
        if not chemical_sequence_symmetric(stack):
            raise SlabError(
                f"Slab for {format_hkl(hkl)} does not have chemical "
                "top/bottom layer symmetry"
            )
    write_dir = write_root / hkl_rel if write_root is not None else None
    return [
        finish_and_write_slab(
            atoms,
            hkl,
            write_dir=write_dir,
            relative_dir=hkl_rel,
            config=config,
            output_dir=output_dir,
            input_path=input_path,
            input_sha256=input_sha256,
            termination_index=1,
            termination_start_layer=0,
            detected_layers=detected_layers,
            temporary_repeats=temporary_repeats,
            stack_key=(),
            layers_used=layers_used,
            progress=progress,
        )
    ]


def write_csv(records: List[Dict[str, Any]], output_dir: Path) -> None:
    fieldnames = [
        "hkl",
        "hkl_h",
        "hkl_k",
        "hkl_l",
        "termination_index",
        "termination_start_layer",
        "folder",
        "formula",
        "natoms",
        "surface_area_angstrom2",
        "layers_requested",
        "layers_used",
        "fixed_layers",
        "relaxed_layers",
        "supercell_a",
        "supercell_b",
        "termination_stack",
        "geometry_ok",
        "chemical_top_bottom_symmetric",
        "polarity_status",
        "space_group",
    ]
    with (output_dir / "surface_summary.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in records:
            dynamics = record["selective_dynamics"]
            writer.writerow(
                {
                    "hkl": record["hkl_label"],
                    "hkl_h": record["hkl"][0],
                    "hkl_k": record["hkl"][1],
                    "hkl_l": record["hkl"][2],
                    "termination_index": record["termination_index"],
                    "termination_start_layer": record[
                        "termination_start_layer"
                    ],
                    "folder": record["folder"],
                    "formula": record["formula"],
                    "natoms": record["natoms"],
                    "surface_area_angstrom2": (
                        f"{record['surface_area_angstrom2']:.6f}"
                    ),
                    "layers_requested": record["layers_requested"],
                    "layers_used": record["layers_used"],
                    "fixed_layers": dynamics["fixed_layers"],
                    "relaxed_layers": dynamics["relaxed_layers"],
                    "supercell_a": record["supercell_a"],
                    "supercell_b": record["supercell_b"],
                    "termination_stack": " | ".join(
                        record["termination_stack_bottom_to_top"]
                    ),
                    "geometry_ok": record["geometry"]["ok"],
                    "chemical_top_bottom_symmetric": record["geometry"][
                        "chemical_top_bottom_symmetric"
                    ],
                    "polarity_status": record["geometry"]["polarity"]["status"],
                    "space_group": record["geometry"]["symmetry"].get(
                        "international"
                    ),
                }
            )


def _has_contents(path: Path) -> bool:
    return path.is_dir() and any(path.iterdir())


def _check_output_destination(
    output_dir: Path,
    *,
    force: bool,
    input_path: Optional[Path],
) -> None:
    cwd = Path.cwd().resolve()
    if output_dir == cwd:
        raise ConfigError(
            "Refusing to use the current working directory as --output-dir; "
            "choose a dedicated output subdirectory"
        )
    if output_dir == output_dir.parent:
        raise ConfigError("Refusing to use the filesystem root as --output-dir")
    if output_dir.exists():
        if not output_dir.is_dir():
            raise OutputExistsError(
                f"Output path exists and is not a directory: {output_dir}"
            )
        if _has_contents(output_dir) and not force:
            raise OutputExistsError(
                f"Output directory is not empty: {output_dir}. "
                "Use --force to replace it."
            )
        if force and input_path is not None:
            try:
                input_path.relative_to(output_dir)
            except ValueError:
                pass
            else:
                raise ConfigError(
                    "Input file is inside --output-dir; --force would remove "
                    "the input structure. Choose another output directory."
                )


def _commit_output(tmp_dir: Path, output_dir: Path, force: bool) -> None:
    backup: Optional[Path] = None
    if output_dir.exists():
        if not output_dir.is_dir():
            raise OutputExistsError(
                f"Output path exists and is not a directory: {output_dir}"
            )
        if any(output_dir.iterdir()):
            if not force:
                raise OutputExistsError(
                    f"Output directory is not empty: {output_dir}. "
                    "Use --force to replace it."
                )
            backup = output_dir.with_name(
                f".{output_dir.name}.backup-{uuid.uuid4().hex[:8]}"
            )
            output_dir.rename(backup)
        else:
            output_dir.rmdir()

    try:
        tmp_dir.rename(output_dir)
    except Exception:
        if backup is not None and not output_dir.exists():
            backup.rename(output_dir)
        raise
    else:
        if backup is not None:
            shutil.rmtree(backup, ignore_errors=True)


def generate_slabs(
    bulk_atoms: Atoms,
    hkls: Sequence[Sequence[int]],
    output_dir: str | Path,
    config: Optional[GenerateConfig] = None,
    *,
    force: bool = False,
    dry_run: bool = False,
    input_path: Optional[str | Path] = None,
    input_sha256: Optional[str] = None,
    progress: Progress = _noop_progress,
) -> GenerationResult:
    """Generate one or more slabs with validated inputs and staged output.

    Files are generated in a temporary sibling directory and moved into place
    only after generation finishes. Existing output is never modified unless
    ``force=True``; replacing it is done via a temporary backup.
    """
    config = config or GenerateConfig()
    config.validate()

    bulk = validate_bulk(bulk_atoms, source=Path(input_path) if input_path else None)
    try:
        hkl_list = parse_hkls(hkls)
    except ValueError as exc:
        raise ConfigError(str(exc)) from exc
    if not hkl_list:
        raise ConfigError("No HKL surfaces were requested")

    resolved_output = Path(output_dir).expanduser().resolve()
    resolved_input = (
        Path(input_path).expanduser().resolve() if input_path is not None else None
    )
    if input_sha256 is None and resolved_input is not None:
        input_sha256 = sha256_file(resolved_input)

    _check_output_destination(
        resolved_output, force=force, input_path=resolved_input
    )

    # Work on a copy so constraints or metadata on the caller's object cannot
    # leak into any slab or between calls.
    work_bulk = bulk.copy()
    work_bulk.set_constraint()

    write_root: Optional[Path] = None
    tmp_dir: Optional[Path] = None
    records: List[Dict[str, Any]] = []
    failures: List[Dict[str, Any]] = []

    try:
        if not dry_run:
            try:
                resolved_output.parent.mkdir(parents=True, exist_ok=True)
            except OSError as exc:
                raise ConfigError(
                    f"Cannot create output parent directory "
                    f"{resolved_output.parent}: {exc}"
                ) from exc
            tmp_dir = Path(
                tempfile.mkdtemp(
                    prefix=f".{resolved_output.name}.tmp-",
                    dir=str(resolved_output.parent),
                )
            )
            write_root = tmp_dir

        for hkl in hkl_list:
            try:
                records.extend(
                    generate_one_surface(
                        work_bulk,
                        hkl,
                        write_root=write_root,
                        output_dir=resolved_output,
                        config=config,
                        input_path=resolved_input,
                        input_sha256=input_sha256,
                        progress=progress,
                    )
                )
            except Exception as exc:
                failures.append(
                    {
                        "hkl": list(hkl),
                        "hkl_label": hkl_label(hkl),
                        "error": str(exc),
                    }
                )
                progress(f"Failed {format_hkl(hkl)}: {exc}")

        manifest: Dict[str, Any] = {
            "facet_version": __version__,
            "ase_version": ase.__version__,
            "input_path": str(resolved_input) if resolved_input else None,
            "input_sha256": input_sha256,
            "output_dir": str(resolved_output),
            "dry_run": dry_run,
            "config": asdict(config),
            "hkls_requested": [list(hkl) for hkl in hkl_list],
            "surfaces_written": 0 if dry_run else len(records),
            "surfaces_planned": len(records),
            "failures": failures,
        }

        committed = False
        if not dry_run:
            assert tmp_dir is not None
            write_csv(records, tmp_dir)
            with (tmp_dir / "run_manifest.json").open(
                "w", encoding="utf-8"
            ) as handle:
                json.dump(manifest, handle, indent=2)
                handle.write("\n")
            _commit_output(tmp_dir, resolved_output, force)
            committed = True
            tmp_dir = None
        return GenerationResult(
            records=records,
            failures=failures,
            output_dir=resolved_output,
            manifest=manifest,
            dry_run=dry_run,
            committed=committed,
        )
    finally:
        if tmp_dir is not None and tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)
