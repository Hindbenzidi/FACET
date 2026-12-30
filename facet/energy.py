#!/usr/bin/env python3
"""Surface-energy calculations and analysis for VASP slab calculations."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence

from ase import Atoms

from .core import InputStructureError, read_bulk, surface_area

# 1 eV/A^2 = 16.02176634 J/m^2 = 16021.76634 mJ/m^2.
EV_A2_TO_MJ_M2 = 1.602176634e-19 * 1e20 * 1000

_TOTEN_RE = re.compile(
    r"free\s+energy\s+TOTEN\s*=\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)"
)


@dataclass(frozen=True)
class SurfaceEnergyResult:
    area_angstrom2: float
    n_surfaces: int
    method: str
    surface_energy_ev_a2: float
    surface_energy_mj_m2: float
    slab_energy_ev: float
    slab_natoms: int
    slab_stoichiometry: Dict[str, int]
    bulk_energy_per_atom_ev: Optional[float] = None


_FATAL_OUTCAR_MARKERS = (
    "VERY BAD NEWS",
    "Fatal error",
    "ZBRENT: fatal error",
    "Error EDDDAV",
    "LAPACK: Routine ZPOTRF failed",
    "internal error in subroutine",
)


def read_outcar_diagnostics(outcar_path: str | Path) -> Dict[str, Any]:
    """Read final energy and conservative convergence diagnostics from OUTCAR.

    The status distinguishes a clean VASP job (presence of the timing/accounting
    footer and no fatal marker), a structurally converged relaxation (VASP's
    ``reached required accuracy`` message), and unverified/incomplete files
    that do not contain enough markers to establish convergence.
    """
    path = Path(outcar_path).expanduser()
    if not path.is_file():
        raise ValueError(f"OUTCAR not found: {path}")

    energy: Optional[float] = None
    energy_records = 0
    timing_footer = False
    ionic_converged = False
    electronic_converged = False
    fatal_error: Optional[str] = None
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if "TOTEN" in line:
                match = _TOTEN_RE.search(line)
                if match:
                    energy = float(match.group(1))
                    energy_records += 1
            if "General timing and accounting informations for this job:" in line:
                timing_footer = True
            if (
                "reached required accuracy - stopping structural energy minimisation"
                in line
            ):
                ionic_converged = True
            if "aborting loop because EDIFF is reached" in line:
                electronic_converged = True
            if fatal_error is None:
                for marker in _FATAL_OUTCAR_MARKERS:
                    if marker.lower() in line.lower():
                        fatal_error = line
                        break

    if energy is None:
        raise ValueError(f"No 'free energy TOTEN' value found in {path}")

    if fatal_error is not None:
        status = "fatal_error"
        converged: Optional[bool] = False
    elif timing_footer:
        if energy_records > 1 and not ionic_converged:
            status = "unconverged_ionic"
            converged = False
        elif not electronic_converged and energy_records <= 1:
            status = "unverified"
            converged = None
        else:
            status = "converged"
            converged = True
    else:
        status = "incomplete"
        converged = None

    return {
        "path": str(path.resolve()),
        "energy_ev": energy,
        "status": status,
        "converged": converged,
        "finished": timing_footer,
        "electronic_converged": electronic_converged,
        "ionic_converged": ionic_converged,
        "n_energy_records": energy_records,
        "fatal_error": fatal_error,
    }


def read_total_energy(outcar_path: str | Path) -> float:
    """Read the final ``free energy TOTEN`` value from an OUTCAR."""
    return float(read_outcar_diagnostics(outcar_path)["energy_ev"])


def _composition(atoms: Atoms) -> Dict[str, int]:
    return dict(sorted(Counter(atoms.get_chemical_symbols()).items()))


def _is_stoichiometric(slab: Atoms, bulk: Atoms, tolerance: float) -> bool:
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


def calculate_surface_energy(
    slab: Atoms,
    slab_energy: float,
    *,
    bulk: Optional[Atoms] = None,
    bulk_energy: Optional[float] = None,
    chemical_potentials: Optional[Mapping[str, float]] = None,
    area: Optional[float] = None,
    n_surfaces: int = 2,
    tolerance: float = 1e-6,
) -> SurfaceEnergyResult:
    """Calculate surface energy from a slab energy.

    For stoichiometric slabs, supply ``bulk`` and total ``bulk_energy``. For
    non-stoichiometric slabs, supply ``chemical_potentials`` in eV keyed by
    element symbol instead. The default convention is two equivalent surfaces
    and area taken from the slab cell vectors a and b.
    """
    if len(slab) == 0:
        raise ValueError("Slab contains no atoms")
    if not math.isfinite(slab_energy):
        raise ValueError("Slab energy must be finite")
    if n_surfaces < 1:
        raise ValueError("n_surfaces must be >= 1")
    if tolerance < 0:
        raise ValueError("tolerance must be >= 0")

    area_value = surface_area(slab) if area is None else float(area)
    if not math.isfinite(area_value) or area_value <= 0:
        raise ValueError(f"Surface area must be finite and > 0 (got {area_value})")

    composition = _composition(slab)
    bulk_energy_per_atom: Optional[float] = None

    if chemical_potentials is not None:
        mu: Dict[str, float] = {}
        for key, value in chemical_potentials.items():
            number = float(value)
            if not math.isfinite(number):
                raise ValueError(f"Chemical potential for {key} must be finite")
            mu[str(key)] = number
        missing = sorted(set(composition) - set(mu))
        if missing:
            raise ValueError(
                "Chemical potentials are missing for: " + ", ".join(missing)
            )
        reference_energy = sum(
            count * mu[element] for element, count in composition.items()
        )
        method = "chemical_potentials"
    else:
        if bulk is None:
            raise ValueError(
                "Bulk structure is required when chemical_potentials are not supplied"
            )
        if len(bulk) == 0:
            raise ValueError("Bulk structure contains no atoms")
        if bulk_energy is None or not math.isfinite(float(bulk_energy)):
            raise ValueError(
                "Bulk total energy is required when chemical_potentials "
                "are not supplied"
            )
        if not _is_stoichiometric(slab, bulk, tolerance):
            raise ValueError(
                "Slab composition is not stoichiometric relative to the bulk; "
                "supply chemical potentials for non-stoichiometric slabs"
            )
        bulk_energy_per_atom = float(bulk_energy) / len(bulk)
        reference_energy = len(slab) * bulk_energy_per_atom
        method = "bulk_reference"

    gamma_ev_a2 = (float(slab_energy) - reference_energy) / (
        n_surfaces * area_value
    )
    gamma_mj_m2 = gamma_ev_a2 * EV_A2_TO_MJ_M2

    return SurfaceEnergyResult(
        area_angstrom2=area_value,
        n_surfaces=n_surfaces,
        method=method,
        surface_energy_ev_a2=gamma_ev_a2,
        surface_energy_mj_m2=gamma_mj_m2,
        slab_energy_ev=float(slab_energy),
        slab_natoms=len(slab),
        slab_stoichiometry=composition,
        bulk_energy_per_atom_ev=bulk_energy_per_atom,
    )


def find_calculation_dirs(base_dir: str | Path) -> List[Path]:
    """Find directories under ``base_dir`` that contain an OUTCAR."""
    base = Path(base_dir).expanduser().resolve()
    if not base.is_dir():
        raise ValueError(f"Base directory not found: {base}")

    dirs = {
        path.parent.resolve()
        for path in base.rglob("OUTCAR")
        if path.is_file()
    }
    return sorted(dirs, key=lambda path: path.relative_to(base).as_posix())


def _display_path(path: Path, base: Path) -> str:
    try:
        relative = path.relative_to(base)
    except ValueError:
        return str(path)
    return "." if str(relative) == "." else relative.as_posix()


def analyze_slab_directories(
    base_dir: str | Path,
    bulk_path: str | Path,
    *,
    bulk_energy: Optional[float] = None,
    bulk_outcar: Optional[str | Path] = None,
    chemical_potentials: Optional[Mapping[str, float]] = None,
    n_surfaces: int = 2,
    tolerance: float = 1e-6,
    require_converged: bool = False,
) -> List[Dict[str, Any]]:
    """Analyze every OUTCAR/CONTCAR calculation below ``base_dir``."""
    if bulk_energy is None and bulk_outcar is not None:
        bulk_energy = read_total_energy(bulk_outcar)
    if bulk_energy is None and chemical_potentials is None:
        raise ValueError(
            "Provide bulk_energy/bulk_outcar or chemical_potentials"
        )

    base = Path(base_dir).expanduser().resolve()
    bulk = read_bulk(bulk_path)
    rows: List[Dict[str, Any]] = []

    for calc_dir in find_calculation_dirs(base):
        label = _display_path(calc_dir, base)
        outcar_path = calc_dir / "OUTCAR"
        contcar_path = calc_dir / "CONTCAR"
        if not contcar_path.is_file():
            rows.append(
                {
                    "path": label,
                    "status": "error",
                    "error": f"CONTCAR not found in {calc_dir}",
                    "surface_energy_ev_a2": None,
                    "surface_energy_mj_m2": None,
                }
            )
            continue

        try:
            slab = read_bulk(contcar_path)
            diagnostics = read_outcar_diagnostics(outcar_path)
            if require_converged and diagnostics["converged"] is not True:
                raise ValueError(
                    "OUTCAR is not confirmed converged "
                    f"(status: {diagnostics['status']}); "
                    "inspect the run or remove --require-converged"
                )
            slab_energy = diagnostics["energy_ev"]
            result = calculate_surface_energy(
                slab,
                slab_energy,
                bulk=bulk,
                bulk_energy=bulk_energy,
                chemical_potentials=chemical_potentials,
                n_surfaces=n_surfaces,
                tolerance=tolerance,
            )
        except Exception as exc:
            rows.append(
                {
                    "path": label,
                    "status": "error",
                    "error": str(exc),
                    "surface_energy_ev_a2": None,
                    "surface_energy_mj_m2": None,
                }
            )
            continue

        row = {
            "path": label,
            "status": "ok",
            "formula": slab.get_chemical_formula(),
            "natoms": len(slab),
            "slab_energy_ev": result.slab_energy_ev,
            "area_angstrom2": result.area_angstrom2,
            "n_surfaces": result.n_surfaces,
            "method": result.method,
            "bulk_energy_per_atom_ev": result.bulk_energy_per_atom_ev,
            "surface_energy_ev_a2": result.surface_energy_ev_a2,
            "surface_energy_mj_m2": result.surface_energy_mj_m2,
            "outcar_status": diagnostics["status"],
            "outcar_converged": diagnostics["converged"],
            "outcar_finished": diagnostics["finished"],
            "ionic_converged": diagnostics["ionic_converged"],
            "electronic_converged": diagnostics["electronic_converged"],
            "fatal_error": diagnostics["fatal_error"],
            "error": None,
        }
        rows.append(row)

    return rows


_CSV_FIELDS = [
    "path",
    "status",
    "formula",
    "natoms",
    "slab_energy_ev",
    "area_angstrom2",
    "n_surfaces",
    "method",
    "bulk_energy_per_atom_ev",
    "surface_energy_ev_a2",
    "surface_energy_mj_m2",
    "outcar_status",
    "outcar_converged",
    "outcar_finished",
    "ionic_converged",
    "electronic_converged",
    "fatal_error",
    "error",
]


def write_results_csv(rows: Iterable[Mapping[str, Any]], path: str | Path) -> Path:
    output_path = Path(path).expanduser()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_CSV_FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field) for field in _CSV_FIELDS})
    return output_path


def plot_surface_energies(
    rows: Iterable[Mapping[str, Any]],
    output_path: str | Path,
    *,
    show: bool = False,
    energy_unit: str = "mj_m2",
) -> Path:
    """Plot successful surface energies with matplotlib (optional dependency)."""
    successful = [row for row in rows if row.get("status") == "ok"]
    if not successful:
        raise ValueError("No successful surface energies to plot")

    try:
        import matplotlib

        if not show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError(
            "Plotting requires matplotlib; install facet[analysis] or "
            "pip install matplotlib"
        ) from exc

    if energy_unit == "ev_a2":
        field = "surface_energy_ev_a2"
        ylabel = "Surface Energy (eV/A^2)"
    elif energy_unit == "mj_m2":
        field = "surface_energy_mj_m2"
        ylabel = "Surface Energy (mJ/m^2)"
    else:
        raise ValueError("energy_unit must be 'ev_a2' or 'mj_m2'")

    ordered = sorted(successful, key=lambda row: row[field])
    labels = [row["path"] for row in ordered]
    values = [row[field] for row in ordered]

    fig, axis = plt.subplots(figsize=(max(7.0, 0.8 * len(labels) + 3.0), 5.0))
    bars = axis.bar(labels, values, color="#4477aa")
    for bar, value in zip(bars, values):
        axis.text(
            bar.get_x() + bar.get_width() / 2.0,
            value,
            f"{value:.3f}",
            ha="center",
            va="bottom" if value >= 0 else "top",
            fontsize=9,
        )
    axis.set_xlabel("Slab")
    axis.set_ylabel(ylabel)
    axis.set_title("Surface Energy")
    axis.axhline(0.0, color="black", linewidth=0.8)
    axis.tick_params(axis="x", rotation=45)
    fig.tight_layout()

    target = Path(output_path).expanduser()
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
    return target


def _parse_chemical_potentials(
    entries: Sequence[str],
) -> Optional[Dict[str, float]]:
    if not entries:
        return None
    potentials: Dict[str, float] = {}
    for entry in entries:
        if "=" not in entry:
            raise ValueError(
                f"Invalid chemical potential {entry!r}; expected ELEMENT=EV"
            )
        element, raw_value = entry.split("=", 1)
        element = element.strip()
        if not element or not re.fullmatch(r"[A-Z][a-z]?", element):
            raise ValueError(f"Invalid element symbol in chemical potential: {entry!r}")
        try:
            value = float(raw_value)
        except ValueError as exc:
            raise ValueError(
                f"Invalid numeric value in chemical potential: {entry!r}"
            ) from exc
        if not math.isfinite(value):
            raise ValueError(f"Chemical potential must be finite: {entry!r}")
        potentials[element] = value
    return potentials


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="facet-energy",
        description=(
            "FACET surface-energy analysis. Calculate surface energies from "
            "VASP OUTCAR/CONTCAR files. Scans all subdirectories containing "
            "OUTCAR recursively."
        ),
    )
    parser.add_argument(
        "base_dir",
        nargs="?",
        default=".",
        help="Directory containing slab calculation subdirectories (default: .)",
    )
    parser.add_argument(
        "--bulk",
        required=True,
        help="Bulk POSCAR/CONTCAR used as the reference structure",
    )
    bulk_energy_group = parser.add_mutually_exclusive_group()
    bulk_energy_group.add_argument(
        "--bulk-energy",
        type=float,
        help="Total bulk energy in eV",
    )
    bulk_energy_group.add_argument(
        "--bulk-outcar",
        help="Bulk OUTCAR containing the total bulk energy",
    )
    parser.add_argument(
        "--chemical-potential",
        action="append",
        default=[],
        metavar="EL=EV",
        help="Chemical potential in eV for an element (repeatable)",
    )
    parser.add_argument(
        "--n-surfaces",
        type=int,
        default=2,
        help="Number of equivalent slab surfaces (default: 2)",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-6,
        help="Composition tolerance for stoichiometry check (default: 1e-6)",
    )
    parser.add_argument(
        "--require-converged",
        action="store_true",
        help=(
            "Only analyze OUTCAR files with confirmed VASP convergence markers; "
            "unverified or unconverged files become errors"
        ),
    )
    parser.add_argument("--csv", metavar="PATH", help="Write results to CSV")
    parser.add_argument(
        "--json", metavar="PATH", dest="json_path", help="Write results to JSON"
    )
    parser.add_argument(
        "--plot",
        metavar="PATH",
        help="Write a surface-energy bar chart (requires matplotlib)",
    )
    parser.add_argument(
        "--plot-unit",
        choices=["ev_a2", "mj_m2"],
        default="mj_m2",
        help="Energy unit in plot (default: mj_m2)",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Show the plot window after saving",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.n_surfaces < 1:
        print("Error: --n-surfaces must be >= 1", file=sys.stderr)
        return 1
    if args.tolerance < 0:
        print("Error: --tolerance must be >= 0", file=sys.stderr)
        return 1

    try:
        chemical_potentials = _parse_chemical_potentials(
            args.chemical_potential
        )
        if (
            chemical_potentials is None
            and args.bulk_energy is None
            and args.bulk_outcar is None
        ):
            raise ValueError(
                "Provide --bulk-energy/--bulk-outcar, or --chemical-potential "
                "for every slab element"
            )
        rows = analyze_slab_directories(
            args.base_dir,
            args.bulk,
            bulk_energy=args.bulk_energy,
            bulk_outcar=args.bulk_outcar,
            chemical_potentials=chemical_potentials,
            n_surfaces=args.n_surfaces,
            tolerance=args.tolerance,
            require_converged=args.require_converged,
        )
    except (ValueError, InputStructureError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    except OSError as exc:
        print(f"Error: filesystem operation failed: {exc}", file=sys.stderr)
        return 1

    if not rows:
        print(
            f"No OUTCAR calculations found under "
            f"{Path(args.base_dir).expanduser().resolve()}",
            file=sys.stderr,
        )
        return 1

    print("Surface energy analysis")
    print(
        f"{'path':<28} {'status':<7} {'formula':<14} "
        f"{'energy (eV/A^2)':>16} {'energy (mJ/m^2)':>18}"
    )
    print("-" * 90)
    for row in rows:
        if row["status"] == "ok":
            print(
                f"{row['path']:<28} {'ok':<7} {row['formula']:<14} "
                f"{row['surface_energy_ev_a2']:>16.6f} "
                f"{row['surface_energy_mj_m2']:>18.6f}"
            )
        else:
            print(
                f"{row['path']:<28} {'error':<7} {'-':<14} "
                f"{'-':>16} {'-':>18}"
            )
            print(f"  {row.get('error')}", file=sys.stderr)

    successful = [row for row in rows if row["status"] == "ok"]
    errors = [row for row in rows if row["status"] != "ok"]

    try:
        if args.csv:
            path = write_results_csv(rows, args.csv)
            print(f"Wrote CSV: {path}")
        if args.json_path:
            target = Path(args.json_path).expanduser()
            target.parent.mkdir(parents=True, exist_ok=True)
            payload = {
                "base_dir": str(Path(args.base_dir).expanduser().resolve()),
                "bulk_path": str(Path(args.bulk).expanduser().resolve()),
                "results": rows,
            }
            with target.open("w", encoding="utf-8") as handle:
                json.dump(payload, handle, indent=2)
                handle.write("\n")
            print(f"Wrote JSON: {target}")
        if args.plot:
            if not successful:
                raise ValueError("No successful surface energies to plot")
            path = plot_surface_energies(
                rows,
                args.plot,
                show=args.show,
                energy_unit=args.plot_unit,
            )
            print(f"Wrote plot: {path}")
    except (ValueError, ImportError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if not successful:
        print("No surface energies were calculated successfully.", file=sys.stderr)
        return 1
    if errors:
        print(f"Errors: {len(errors)}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
