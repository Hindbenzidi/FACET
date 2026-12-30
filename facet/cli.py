#!/usr/bin/env python3
"""Command-line interface for slab generation."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional, Sequence

from . import __version__
from .core import (
    ConfigError,
    GenerateConfig,
    InputStructureError,
    OutputExistsError,
    SlabError,
    generate_slabs,
    read_bulk,
)
from .hkl import (
    HKL,
    PRESET_HKLS,
    format_hkl,
    hkl_label,
    parse_hkl_selection,
    validate_hkl,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="facet",
        description=(
            "FACET: Crystallographic Surface Generation Toolkit. "
            "Generate ASE slabs for Miller indices, with optional selective "
            "dynamics, families, and termination candidates."
        ),
    )
    parser.add_argument(
        "input_path",
        nargs="?",
        default="POSCAR",
        help="Input bulk structure (POSCAR, CONTCAR, CIF, etc.; default: POSCAR)",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="ase_surfaces_hkl1",
        help="Dedicated output directory (default: ase_surfaces_hkl1)",
    )
    parser.add_argument(
        "--layers",
        type=int,
        default=4,
        help="Exact number of real atomic layers to keep (default: 4)",
    )
    parser.add_argument(
        "--vacuum",
        type=float,
        default=15.0,
        help="Total vacuum thickness in angstrom (default: 15.0)",
    )
    parser.add_argument(
        "--supercell-a",
        type=int,
        default=1,
        help="Repeat slab along surface a (default: 1)",
    )
    parser.add_argument(
        "--supercell-b",
        type=int,
        default=1,
        help="Repeat slab along surface b (default: 1)",
    )
    parser.add_argument(
        "--relax-top-layers",
        type=int,
        default=2,
        help="Number of top layers allowed to move (default: 2)",
    )
    parser.add_argument(
        "--layer-tolerance",
        type=float,
        default=0.35,
        help="Maximum z gap in angstrom inside one atomic layer (default: 0.35)",
    )
    parser.add_argument(
        "--max-ase-repeats",
        type=int,
        default=8,
        help="Maximum temporary ASE repeats used to find enough layers (default: 8)",
    )
    parser.add_argument(
        "--terminations",
        action="store_true",
        help="Generate shifted atomic-layer windows as termination candidates",
    )
    parser.add_argument(
        "--write-cif",
        action="store_true",
        help="Also write slab.cif in each generated slab directory",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace an existing non-empty output directory atomically",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate and build in memory without writing files",
    )

    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--hkl",
        nargs=3,
        type=int,
        metavar=("H", "K", "L"),
        help="Generate one HKL non-interactively",
    )
    mode.add_argument(
        "--all",
        action="store_true",
        dest="all_hkls",
        help="Generate the 7 preset HKLs up to 1 without prompting",
    )
    mode.add_argument(
        "--hkls",
        metavar="SPEC",
        help=(
            "Non-interactive mixed selection, e.g. "
            "'211,-111,{110}' or '(2 1 1),-111'"
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"facet {__version__}",
    )
    return parser


def interactive_select_hkls() -> List[HKL]:
    """Prompt for one or more HKLs until a valid selection is entered."""
    print("\nAvailable surfaces (preset Miller indices):")
    for index, hkl in enumerate(PRESET_HKLS, start=1):
        print(f"  [{index}]  {hkl_label(hkl)}  {format_hkl(hkl)}")
    print(f"  [a]  all ({len(PRESET_HKLS)} surfaces)")
    print()
    print("  Custom HKL     : 211  -111  1-11  (2,1,1)  (-2 1 1)")
    print("  Family {hkl}   : {111}  {211}  (all signed permutations)")
    print("  Combine        : 1,3,211,{110}   (menu picks, HKLs, families)")
    print()

    while True:
        try:
            raw = input("Select surface(s): ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nAborted.", file=sys.stderr)
            raise SystemExit(1) from None

        try:
            selected = parse_hkl_selection(raw, allow_menu=True)
        except ValueError as exc:
            print(f"  {exc}", file=sys.stderr)
            continue

        labels = ", ".join(
            f"{format_hkl(hkl)}" for hkl in selected
        )
        print(f"  Selected: {labels}\n")
        return selected


def _resolve_hkl_selection(args: argparse.Namespace) -> List[HKL]:
    if args.hkl is not None:
        return [validate_hkl(args.hkl)]
    if args.all_hkls:
        return list(PRESET_HKLS)
    if args.hkls is not None:
        return parse_hkl_selection(args.hkls, allow_menu=False)
    return interactive_select_hkls()


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        config = GenerateConfig(
            layers=args.layers,
            vacuum=args.vacuum,
            supercell_a=args.supercell_a,
            supercell_b=args.supercell_b,
            relax_top_layers=args.relax_top_layers,
            layer_tolerance=args.layer_tolerance,
            max_ase_repeats=args.max_ase_repeats,
            terminations=args.terminations,
            write_cif=args.write_cif,
        )
    except ConfigError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    input_path = Path(args.input_path).expanduser().resolve()
    try:
        bulk_atoms = read_bulk(input_path)
    except InputStructureError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    try:
        hkls = _resolve_hkl_selection(args)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    output_dir = Path(args.output_dir).expanduser().resolve()

    print("Slab generator")
    print(f"Input      : {input_path}")
    print(f"Output     : {output_dir}")
    print(f"HKLs       : {', '.join(hkl_label(hkl) for hkl in hkls)}")
    print(f"Layers     : {config.layers}")
    print(
        f"Moving     : top {min(config.relax_top_layers, config.layers)} layer(s)"
    )
    print(
        f"Fixed      : "
        f"{max(config.layers - config.relax_top_layers, 0)} lower layer(s)"
    )
    print(f"Vacuum     : {config.vacuum:.2f} A total")
    print(f"Supercell  : {config.supercell_a} x {config.supercell_b}")
    print(f"Terminations: {'yes' if config.terminations else 'no'}")
    print(f"Bulk atoms : {len(bulk_atoms)}")

    try:
        result = generate_slabs(
            bulk_atoms,
            hkls,
            output_dir,
            config,
            force=args.force,
            dry_run=args.dry_run,
            input_path=input_path,
            progress=print,
        )
    except (ConfigError, InputStructureError, OutputExistsError, SlabError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    except OSError as exc:
        print(f"Error: filesystem operation failed: {exc}", file=sys.stderr)
        return 1

    if result.dry_run:
        print(
            f"Dry run: no files written. Surfaces planned: "
            f"{len(result.records)}"
        )
    else:
        print(f"Done. Surfaces written: {len(result.records)}")
        print(f"Manifest: {result.output_dir / 'run_manifest.json'}")

    if result.failures:
        print(f"Failures: {len(result.failures)}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
