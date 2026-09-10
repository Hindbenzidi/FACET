#!/usr/bin/env python3
"""ASE surface generator with interactive HKL selection.

Run without --hkl or --all to get an interactive menu that lets you pick
one or more surfaces from the standard positive Miller indices up to 1:
001, 010, 011, 100, 101, 110, 111.

The script writes one POSCAR per HKL. The top N layers are allowed to move
and all deeper layers are fixed with VASP selective dynamics flags.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from itertools import permutations
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np
from ase.build import surface
from ase.constraints import FixAtoms
from ase.io import read, write


HKLS_UP_TO_1: List[Tuple[int, int, int]] = [
    (0, 0, 1),
    (0, 1, 0),
    (0, 1, 1),
    (1, 0, 0),
    (1, 0, 1),
    (1, 1, 0),
    (1, 1, 1),
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate simple ASE slabs for all positive HKLs up to 1."
    )
    parser.add_argument("input_path", nargs="?", default="POSCAR", help="Input POSCAR/CONTCAR/CIF")
    parser.add_argument("-o", "--output-dir", default="ase_surfaces_hkl1", help="Output directory")
    parser.add_argument("--layers", type=int, default=4, help="Exact number of real atomic layers to keep")
    parser.add_argument("--vacuum", type=float, default=15.0, help="Total vacuum thickness in angstrom")
    parser.add_argument("--supercell-a", type=int, default=1, help="Repeat slab along surface a")
    parser.add_argument("--supercell-b", type=int, default=1, help="Repeat slab along surface b")
    parser.add_argument("--relax-top-layers", type=int, default=2, help="Number of top layers allowed to move")
    parser.add_argument("--layer-tolerance", type=float, default=0.35, help="Maximum z gap in angstrom inside one atomic layer")
    parser.add_argument("--max-ase-repeats", type=int, default=8, help="Maximum temporary ASE repeats used to find enough atomic layers")
    parser.add_argument("--terminations", action="store_true", help="Generate shifted atomic-layer windows as simple termination candidates")
    parser.add_argument("--hkl", nargs=3, type=int, metavar=("H", "K", "L"), help="Generate only one HKL (non-interactive)")
    parser.add_argument("--all", action="store_true", dest="all_hkls", help="Generate all HKLs without interactive prompt")
    parser.add_argument("--write-cif", action="store_true", help="Also write slab.cif")
    return parser


def parse_hkl_token(token: str) -> Tuple[int, int, int]:
    """Parse an HKL token.

    Accepts:
      space/comma-separated : '-1 1 1'  '2,1,1'
      compact single-digit  : '211'  '-111'  '1-11'  '-1-1-1'
    """
    # space / comma separated: "-1 1 1", "2,1,1"
    parts = re.split(r"[\s,]+", token.strip())
    if len(parts) == 3:
        try:
            return tuple(int(p) for p in parts)  # type: ignore[return-value]
        except ValueError:
            pass

    # compact form: each index is one digit, possibly preceded by '-'
    # regex captures groups like (-?\d) for each of h, k, l
    m = re.fullmatch(r"(-?\d)(-?\d)(-?\d)", token)
    if m:
        return (int(m.group(1)), int(m.group(2)), int(m.group(3)))

    raise ValueError(token)


def hkl_family(hkl: Tuple[int, int, int]) -> List[Tuple[int, int, int]]:
    """Return all unique surfaces in the crystallographic {hkl} family.

    Generates every permutation of the index magnitudes, then applies all
    sign combinations (±) to non-zero components.
    """
    members: Set[Tuple[int, int, int]] = set()
    for perm in permutations((abs(hkl[0]), abs(hkl[1]), abs(hkl[2]))):
        signs = [[-1, 1] if v != 0 else [1] for v in perm]
        for s0 in signs[0]:
            for s1 in signs[1]:
                for s2 in signs[2]:
                    members.add((s0 * perm[0], s1 * perm[1], s2 * perm[2]))
    return sorted(members)


def fmt_hkl(hkl: Tuple[int, int, int]) -> str:
    return "".join(str(v) for v in hkl)


def interactive_select_hkls() -> List[Tuple[int, int, int]]:
    """Show a numbered menu and return the user-selected HKLs."""
    print("\nAvailable surfaces (preset Miller indices):")
    for i, hkl in enumerate(HKLS_UP_TO_1, start=1):
        print(f"  [{i}]  {fmt_hkl(hkl)}")
    print(f"  [a]  all ({len(HKLS_UP_TO_1)} surfaces)")
    print()
    print("  Custom HKL    : 211  -111  1-11  -2 1 1")
    print("  Family {{hkl}}  : {111}  {211}  (all sign+permutation variants)")
    print("  Combine       : 1,3,211,{110}")
    print()

    while True:
        try:
            raw = input("Select surface(s): ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nAborted.", file=sys.stderr)
            raise SystemExit(1)

        if not raw:
            print("  Please enter at least one choice.", file=sys.stderr)
            continue

        if raw.lower() == "a":
            return list(HKLS_UP_TO_1)

        # split on commas; preserve {...} blocks and space-separated triplets
        # first pass: extract {family} tokens, then split remainder by space/comma
        raw_items: List[str] = []
        remainder = raw
        for family_match in re.finditer(r"\{[^}]+\}", raw):
            raw_items.append(family_match.group())
        remainder_clean = re.sub(r"\{[^}]+\}", " ", raw)
        raw_items += [t for t in re.split(r"[\s,]+", remainder_clean) if t]

        selected: List[Tuple[int, int, int]] = []
        valid = True

        idx = 0
        while idx < len(raw_items):
            token = raw_items[idx]

            # {hkl} family notation
            family_m = re.fullmatch(r"\{(.+)\}", token)
            if family_m:
                try:
                    seed = parse_hkl_token(family_m.group(1).strip())
                    members = hkl_family(seed)
                    labels = ", ".join(fmt_hkl(m) for m in members)
                    print(f"  Family {{{fmt_hkl(seed)}}}: {labels} ({len(members)} surfaces)")
                    for m in members:
                        if m not in selected:
                            selected.append(m)
                    idx += 1
                    continue
                except ValueError:
                    print(f"  Cannot parse family token '{token}'.", file=sys.stderr)
                    valid = False
                    break

            # numbered menu pick (single digit 1–7)
            if token.isdigit() and 1 <= int(token) <= len(HKLS_UP_TO_1) and len(token) == 1:
                hkl = HKLS_UP_TO_1[int(token) - 1]
                if hkl not in selected:
                    selected.append(hkl)
                idx += 1
                continue

            # try 3-token space-separated triplet: "-1 1 1" → three tokens
            if idx + 2 < len(raw_items):
                triple = " ".join(raw_items[idx:idx + 3])
                try:
                    hkl = parse_hkl_token(triple)
                    if hkl not in selected:
                        selected.append(hkl)
                    idx += 3
                    continue
                except ValueError:
                    pass

            # single compact token: "211", "-111", "1-11"
            try:
                hkl = parse_hkl_token(token)
                if hkl not in selected:
                    selected.append(hkl)
                idx += 1
                continue
            except ValueError:
                pass

            print(
                f"  Cannot parse '{token}' — use menu numbers 1–{len(HKLS_UP_TO_1)}, "
                "HKL like 211 / -111 / 1-11, or {hkl} for a family.",
                file=sys.stderr,
            )
            valid = False
            break

        if valid and selected:
            labels = ", ".join(fmt_hkl(s) for s in selected)
            print(f"  Selected: {labels}\n")
            return selected


def compact_hkl(hkl: Sequence[int]) -> str:
    """Return a filesystem-safe label: negative indices use 'm' prefix (bar notation)."""
    return "".join(("m" + str(abs(int(v))) if int(v) < 0 else str(int(v))) for v in hkl)


def formula_from_symbols(symbols: Sequence[str]) -> str:
    counts: Dict[str, int] = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0) + 1
    return "".join(f"{symbol}{counts[symbol] if counts[symbol] > 1 else ''}" for symbol in sorted(counts))


def surface_area(atoms) -> float:
    return float(np.linalg.norm(np.cross(np.array(atoms.cell[0]), np.array(atoms.cell[1]))))


def detect_atomic_layers(atoms, tolerance: float) -> Tuple[np.ndarray, int]:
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


def layer_formula_key(candidate, layer_ids: np.ndarray, start_layer: int, requested_layers: int) -> Tuple[str, ...]:
    symbols = np.array(candidate.get_chemical_symbols())
    key = []
    for layer in range(start_layer, start_layer + requested_layers):
        layer_symbols = symbols[layer_ids == layer].tolist()
        key.append(formula_from_symbols(layer_symbols))
    return tuple(key)


def slice_layer_window(candidate, layer_ids: np.ndarray, start_layer: int, requested_layers: int):
    keep_layers = set(range(start_layer, start_layer + requested_layers))
    keep_indices = [index for index, layer_id in enumerate(layer_ids) if int(layer_id) in keep_layers]
    slab = candidate[keep_indices]
    kept_layer_ids = np.array([layer_ids[index] for index in keep_indices], dtype=int)
    layer_order = {old_layer: new_layer for new_layer, old_layer in enumerate(sorted(set(kept_layer_ids.tolist())))}
    slab.new_array("surface_layer", np.array([layer_order[int(layer_id)] for layer_id in kept_layer_ids], dtype=int))
    return slab


def build_real_layer_slab(bulk_atoms, hkl: Tuple[int, int, int], requested_layers: int, tolerance: float, max_repeats: int):
    last_count = 0
    for temporary_repeats in range(1, max_repeats + 1):
        candidate = surface(
            bulk_atoms,
            hkl,
            layers=temporary_repeats,
            vacuum=0.0,
            periodic=False,
        )
        layer_ids, n_layers = detect_atomic_layers(candidate, tolerance)
        last_count = n_layers
        if n_layers < requested_layers:
            continue

        slab = slice_layer_window(candidate, layer_ids, 0, requested_layers)
        return slab, n_layers, temporary_repeats

    raise ValueError(
        f"only found {last_count} atomic layer(s) after {max_repeats} temporary ASE repeat(s); "
        "increase --max-ase-repeats or --layer-tolerance"
    )


def build_termination_slabs(bulk_atoms, hkl: Tuple[int, int, int], requested_layers: int, tolerance: float, max_repeats: int):
    last_count = 0
    for temporary_repeats in range(1, max_repeats + 1):
        candidate = surface(
            bulk_atoms,
            hkl,
            layers=temporary_repeats,
            vacuum=0.0,
            periodic=False,
        )
        layer_ids, n_layers = detect_atomic_layers(candidate, tolerance)
        last_count = n_layers
        if n_layers < requested_layers:
            continue

        slabs = []
        seen = set()
        max_start = n_layers - requested_layers
        for start_layer in range(max_start + 1):
            key = layer_formula_key(candidate, layer_ids, start_layer, requested_layers)
            if key in seen:
                continue
            seen.add(key)
            slabs.append(
                {
                    "start_layer": start_layer,
                    "stack_key": key,
                    "slab": slice_layer_window(candidate, layer_ids, start_layer, requested_layers),
                }
            )

        return slabs, n_layers, temporary_repeats

    raise ValueError(
        f"only found {last_count} atomic layer(s) after {max_repeats} temporary ASE repeat(s); "
        "increase --max-ase-repeats or --layer-tolerance"
    )


def apply_top_layer_constraints(atoms, layers: int, relax_top_layers: int) -> Dict[str, object]:
    layer_ids = np.array(atoms.arrays["surface_layer"], dtype=int)
    relaxed_layers = min(relax_top_layers, layers)
    fixed_layers = max(layers - relaxed_layers, 0)
    relaxed_start = layers - relaxed_layers

    fixed_mask = layer_ids < relaxed_start
    if np.any(fixed_mask):
        atoms.set_constraint(FixAtoms(mask=fixed_mask.tolist()))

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
                "relaxation": "relaxed" if layer >= relaxed_start else "fixed",
            }
        )

    return {
        "n_layers": layers,
        "fixed_layers": fixed_layers,
        "relaxed_layers": relaxed_layers,
        "rule": f"top {relaxed_layers} layer(s) relaxed; all deeper layers fixed",
        "layers_bottom_to_top": layer_table,
    }


def write_layer_report(layer_info: Dict[str, object]) -> None:
    print("  layers:")
    for layer in layer_info["layers_bottom_to_top"]:
        print(
            "    "
            f"{layer['layer_index_from_bottom']:>2} bottom / "
            f"{layer['layer_index_from_top']:>2} top : "
            f"{layer['natoms']:>4} atoms {layer['formula']} -> {layer['relaxation']}"
        )


def finish_and_write_slab(
    atoms,
    hkl: Tuple[int, int, int],
    slab_dir: Path,
    args: argparse.Namespace,
    termination_index: int,
    termination_start_layer: int,
    detected_layers: int,
    temporary_repeats: int,
    stack_key: Tuple[str, ...],
) -> Dict[str, object]:
    if args.supercell_a > 1 or args.supercell_b > 1:
        atoms = atoms.repeat((args.supercell_a, args.supercell_b, 1))

    atoms.wrap()
    atoms.center(vacuum=args.vacuum / 2.0, axis=2)
    layer_info = apply_top_layer_constraints(atoms, args.layers, args.relax_top_layers)

    poscar_path = slab_dir / "POSCAR"
    write(str(poscar_path), atoms, format="vasp", direct=True, sort=True, vasp5=True)
    if args.write_cif:
        write(str(slab_dir / "slab.cif"), atoms)

    summary = {
        "hkl": list(hkl),
        "termination_index": termination_index,
        "termination_start_layer": termination_start_layer,
        "termination_stack_bottom_to_top": list(stack_key),
        "detected_atomic_layers_in_temporary_slab": detected_layers,
        "temporary_ase_repeats": temporary_repeats,
        "folder": str(slab_dir),
        "poscar": str(poscar_path),
        "formula": atoms.get_chemical_formula(),
        "natoms": len(atoms),
        "surface_area_angstrom2": surface_area(atoms),
        "cell_lengths_angstrom": [float(value) for value in atoms.cell.lengths()],
        "layers_requested": args.layers,
        "vacuum_requested_angstrom": args.vacuum,
        "supercell_a": args.supercell_a,
        "supercell_b": args.supercell_b,
        "selective_dynamics": layer_info,
    }

    with (slab_dir / "summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")

    print(f"  wrote: {poscar_path}")
    print(
        "  size : "
        f"{len(atoms)} atoms, {args.layers} layers, "
        f"{layer_info['relaxed_layers']} moving layer(s), {layer_info['fixed_layers']} fixed layer(s)"
    )
    write_layer_report(layer_info)
    return summary


def generate_one_surface(
    bulk_atoms,
    hkl: Tuple[int, int, int],
    output_dir: Path,
    args: argparse.Namespace,
) -> List[Dict[str, object]]:
    hkl_label = compact_hkl(hkl)
    hkl_dir = output_dir / hkl_label
    hkl_dir.mkdir(parents=True, exist_ok=True)

    print(f"Generating hkl {hkl} with ASE, real atomic layers={args.layers}")
    if args.terminations:
        termination_slabs, detected_layers, temporary_repeats = build_termination_slabs(
            bulk_atoms,
            hkl,
            requested_layers=args.layers,
            tolerance=args.layer_tolerance,
            max_repeats=args.max_ase_repeats,
        )
        print(
            "  cut  : "
            f"temporary ASE repeats={temporary_repeats}, detected atomic layers={detected_layers}, "
            f"unique terminations={len(termination_slabs)}"
        )
        records = []
        for index, payload in enumerate(termination_slabs, start=1):
            slab_dir = hkl_dir / f"term_{index:02d}"
            slab_dir.mkdir(parents=True, exist_ok=True)
            print(
                "  term : "
                f"{index:02d}, source layer {payload['start_layer'] + 1}, "
                f"stack={' | '.join(payload['stack_key'])}"
            )
            records.append(
                finish_and_write_slab(
                    payload["slab"],
                    hkl,
                    slab_dir,
                    args,
                    termination_index=index,
                    termination_start_layer=payload["start_layer"],
                    detected_layers=detected_layers,
                    temporary_repeats=temporary_repeats,
                    stack_key=payload["stack_key"],
                )
            )
        return records

    atoms, detected_layers, temporary_repeats = build_real_layer_slab(
        bulk_atoms,
        hkl,
        requested_layers=args.layers,
        tolerance=args.layer_tolerance,
        max_repeats=args.max_ase_repeats,
    )
    print(
        "  cut  : "
        f"temporary ASE repeats={temporary_repeats}, detected atomic layers={detected_layers}, kept={args.layers}"
    )
    return [
        finish_and_write_slab(
            atoms,
            hkl,
            hkl_dir,
            args,
            termination_index=1,
            termination_start_layer=0,
            detected_layers=detected_layers,
            temporary_repeats=temporary_repeats,
            stack_key=(),
        )
    ]


def write_csv(records: List[Dict[str, object]], output_dir: Path) -> None:
    with (output_dir / "surface_summary.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "hkl",
                "termination_index",
                "termination_start_layer",
                "folder",
                "formula",
                "natoms",
                "surface_area_angstrom2",
                "layers_requested",
                "fixed_layers",
                "relaxed_layers",
                "supercell_a",
                "supercell_b",
            ],
        )
        writer.writeheader()
        for record in records:
            dyn = record["selective_dynamics"]
            writer.writerow(
                {
                    "hkl": compact_hkl(record["hkl"]),
                    "termination_index": record["termination_index"],
                    "termination_start_layer": record["termination_start_layer"],
                    "folder": record["folder"],
                    "formula": record["formula"],
                    "natoms": record["natoms"],
                    "surface_area_angstrom2": f"{record['surface_area_angstrom2']:.6f}",
                    "layers_requested": record["layers_requested"],
                    "fixed_layers": dyn["fixed_layers"],
                    "relaxed_layers": dyn["relaxed_layers"],
                    "supercell_a": record["supercell_a"],
                    "supercell_b": record["supercell_b"],
                }
            )


def main() -> int:
    args = build_parser().parse_args()
    if args.layers < 1:
        print("Error: --layers must be >= 1", file=sys.stderr)
        return 1
    if args.relax_top_layers < 0:
        print("Error: --relax-top-layers must be >= 0", file=sys.stderr)
        return 1
    if args.supercell_a < 1 or args.supercell_b < 1:
        print("Error: supercell values must be >= 1", file=sys.stderr)
        return 1
    if args.layer_tolerance <= 0:
        print("Error: --layer-tolerance must be > 0", file=sys.stderr)
        return 1
    if args.max_ase_repeats < 1:
        print("Error: --max-ase-repeats must be >= 1", file=sys.stderr)
        return 1

    input_path = Path(args.input_path).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    if not input_path.exists():
        print(f"Error: input file not found: {input_path}", file=sys.stderr)
        return 1

    output_dir.mkdir(parents=True, exist_ok=True)
    if args.hkl:
        hkls = [tuple(args.hkl)]
    elif args.all_hkls:
        hkls = list(HKLS_UP_TO_1)
    else:
        hkls = interactive_select_hkls()

    print("Simple ASE surface generator")
    print(f"Input      : {input_path}")
    print(f"Output     : {output_dir}")
    print(f"HKLs       : {', '.join(compact_hkl(hkl) for hkl in hkls)}")
    print(f"Layers     : {args.layers}")
    print(f"Moving     : top {min(args.relax_top_layers, args.layers)} layer(s)")
    print(f"Fixed      : {max(args.layers - args.relax_top_layers, 0)} lower layer(s)")
    print(f"Vacuum     : {args.vacuum:.2f} A total")
    print(f"Supercell  : {args.supercell_a} x {args.supercell_b}")
    print(f"Terminations: {'yes' if args.terminations else 'no'}")

    bulk_atoms = read(str(input_path))
    print(f"Bulk atoms : {len(bulk_atoms)}")

    records = []
    failures = []
    for hkl in hkls:
        try:
            records.extend(generate_one_surface(bulk_atoms, hkl, output_dir, args))
        except Exception as exc:
            failures.append({"hkl": list(hkl), "error": str(exc)})
            print(f"Failed hkl {hkl}: {exc}", file=sys.stderr)

    write_csv(records, output_dir)
    manifest = {
        "input_path": str(input_path),
        "output_dir": str(output_dir),
        "hkls_requested": [list(hkl) for hkl in hkls],
        "surfaces_written": len(records),
        "failures": failures,
    }
    with (output_dir / "run_manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)
        handle.write("\n")

    print(f"Done. Surfaces written: {len(records)}")
    if failures:
        print(f"Failures: {len(failures)}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
