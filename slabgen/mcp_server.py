#!/usr/bin/env python3
"""Optional MCP server exposing read-only helpers and slab generation."""

from __future__ import annotations

import json
import os
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from . import __version__
from .core import (
    GenerateConfig,
    inspect_structure,
    read_bulk,
)
from .core import generate_slabs as core_generate_slabs
from .energy import (
    calculate_surface_energy,
    read_total_energy,
)
from .hkl import (
    PRESET_HKLS,
    format_hkl,
    hkl_label,
    parse_hkl_selection,
)


def _allowed_output_roots() -> List[Path]:
    raw = os.environ.get("SLABGEN_MCP_OUTPUT_ROOTS", "").strip()
    if raw:
        roots = [
            Path(part).expanduser().resolve()
            for part in raw.split(os.pathsep)
            if part.strip()
        ]
        return roots or [Path.cwd().resolve()]
    return [Path.cwd().resolve()]


def _ensure_allowed_output_dir(output_dir: str | Path) -> Path:
    resolved = Path(output_dir).expanduser().resolve()
    roots = _allowed_output_roots()
    for root in roots:
        try:
            resolved.relative_to(root)
        except ValueError:
            continue
        return resolved
    root_list = os.pathsep.join(str(root) for root in roots)
    raise ValueError(
        f"Output directory {resolved} is outside allowed MCP output roots "
        f"({root_list}). Set SLABGEN_MCP_OUTPUT_ROOTS to permit another location."
    )


def mcp_list_surfaces() -> List[Dict[str, Any]]:
    """Return the preset surface HKLs without modifying any files."""
    return [
        {
            "hkl": list(hkl),
            "label": hkl_label(hkl),
            "readable": format_hkl(hkl),
        }
        for hkl in PRESET_HKLS
    ]


def mcp_inspect_structure(path: str) -> Dict[str, Any]:
    """Read a structure and return its composition and cell metadata."""
    return inspect_structure(path)


def mcp_generate_slabs(
    input_path: str,
    hkls: Optional[Sequence[str]] = None,
    *,
    layers: int = 4,
    vacuum: float = 15.0,
    supercell_a: int = 1,
    supercell_b: int = 1,
    relax_top_layers: int = 2,
    layer_tolerance: float = 0.35,
    max_ase_repeats: int = 8,
    terminations: bool = False,
    write_cif: bool = False,
    output_dir: str = "ase_surfaces_hkl1",
    dry_run: bool = True,
    force: bool = False,
) -> Dict[str, Any]:
    """Generate slabs, defaulting to dry-run and never executing shell jobs.

    ``hkls`` accepts compact tokens, triplets, or families, e.g.
    ``["211", "-111", "{110}"]``. If omitted, the seven preset HKLs are used.
    When ``dry_run=False`` the output directory must be inside an allowed root
    (current working directory by default or SLABGEN_MCP_OUTPUT_ROOTS).
    """
    if hkls is None:
        spec = ",".join(hkl_label(hkl) for hkl in PRESET_HKLS)
    else:
        spec = ",".join(str(item) for item in hkls)
    parsed_hkls = parse_hkl_selection(spec, allow_menu=False)

    config = GenerateConfig(
        layers=layers,
        vacuum=vacuum,
        supercell_a=supercell_a,
        supercell_b=supercell_b,
        relax_top_layers=relax_top_layers,
        layer_tolerance=layer_tolerance,
        max_ase_repeats=max_ase_repeats,
        terminations=terminations,
        write_cif=write_cif,
    )

    if dry_run:
        resolved_output = Path(output_dir).expanduser().resolve()
    else:
        resolved_output = _ensure_allowed_output_dir(output_dir)

    resolved_input = Path(input_path).expanduser().resolve()
    bulk = read_bulk(resolved_input)
    result = core_generate_slabs(
        bulk,
        parsed_hkls,
        resolved_output,
        config,
        force=force,
        dry_run=dry_run,
        input_path=resolved_input,
    )

    return {
        "slabgen_version": __version__,
        "output_dir": str(result.output_dir),
        "dry_run": result.dry_run,
        "committed": result.committed,
        "surfaces_planned": len(result.records),
        "failures": result.failures,
        "manifest": result.manifest,
        "surfaces": [
            {
                "hkl": record["hkl"],
                "hkl_label": record["hkl_label"],
                "hkl_readable": record["hkl_readable"],
                "termination_index": record["termination_index"],
                "termination_key": record["termination_key"],
                "folder": record["folder"],
                "poscar": record["poscar"],
                "formula": record["formula"],
                "natoms": record["natoms"],
                "surface_area_angstrom2": record["surface_area_angstrom2"],
                "fixed_layers": record["selective_dynamics"]["fixed_layers"],
                "relaxed_layers": record["selective_dynamics"]["relaxed_layers"],
                "selective_dynamics": record["selective_dynamics"],
            }
            for record in result.records
        ],
    }


def mcp_read_run_summary(output_dir: str) -> Dict[str, Any]:
    """Read ``run_manifest.json`` from a generated output directory."""
    path = Path(output_dir).expanduser().resolve() / "run_manifest.json"
    if not path.is_file():
        raise FileNotFoundError(f"Run manifest not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    return {
        "manifest_path": str(path),
        "manifest": manifest,
    }


def mcp_calculate_surface_energy(
    slab_path: str,
    slab_outcar: str,
    bulk_path: str,
    *,
    bulk_energy: Optional[float] = None,
    bulk_outcar: Optional[str] = None,
    chemical_potentials: Optional[Dict[str, float]] = None,
    n_surfaces: int = 2,
) -> Dict[str, Any]:
    """Calculate a surface energy from explicit slab/bulk files, read-only."""
    if bulk_energy is None and bulk_outcar is not None:
        bulk_energy = read_total_energy(bulk_outcar)
    if bulk_energy is None and chemical_potentials is None:
        raise ValueError("Provide bulk_energy, bulk_outcar, or chemical_potentials")

    slab = read_bulk(slab_path)
    bulk = read_bulk(bulk_path)
    slab_energy = read_total_energy(slab_outcar)
    result = calculate_surface_energy(
        slab,
        slab_energy,
        bulk=bulk,
        bulk_energy=bulk_energy,
        chemical_potentials=chemical_potentials,
        n_surfaces=n_surfaces,
    )
    payload = asdict(result)
    payload["slab_path"] = str(Path(slab_path).expanduser().resolve())
    payload["slab_outcar"] = str(Path(slab_outcar).expanduser().resolve())
    payload["bulk_path"] = str(Path(bulk_path).expanduser().resolve())
    payload["formula"] = slab.get_chemical_formula()
    return payload


def create_server():
    """Create the MCP server; requires the optional ``mcp`` package.

    Supports both MCP 1.x (``FastMCP``) and 2.x (``MCPServer``).
    """
    try:
        from mcp.server.mcpserver import MCPServer as ServerClass
    except ImportError:
        try:
            from mcp.server.fastmcp import FastMCP as ServerClass
        except ImportError as exc:
            raise ImportError(
                "MCP support requires the optional 'mcp' package. "
                "Install with: pip install 'slabgen[mcp]'"
            ) from exc

    server = ServerClass(
        "slabgen",
        instructions=(
            "Generate ASE slabs and inspect structures. Generation defaults "
            "to dry_run=True; writes are restricted to allowed roots. "
            "This server never executes VASP or shell commands and never "
            "creates or copies POTCAR files."
        ),
    )

    @server.tool()
    def list_surfaces() -> List[Dict[str, Any]]:
        """List the seven preset positive Miller indices up to 1."""
        return mcp_list_surfaces()

    @server.tool()
    def inspect_structure(path: str) -> Dict[str, Any]:
        """Inspect a POSCAR/CONTCAR/CIF structure and return cell metadata."""
        return mcp_inspect_structure(path)

    @server.tool()
    def generate_slabs(
        input_path: str,
        hkls: Optional[List[str]] = None,
        layers: int = 4,
        vacuum: float = 15.0,
        supercell_a: int = 1,
        supercell_b: int = 1,
        relax_top_layers: int = 2,
        layer_tolerance: float = 0.35,
        max_ase_repeats: int = 8,
        terminations: bool = False,
        write_cif: bool = False,
        output_dir: str = "ase_surfaces_hkl1",
        dry_run: bool = True,
        force: bool = False,
    ) -> Dict[str, Any]:
        """Generate slabs; defaults to dry-run. Never runs shell/VASP jobs."""
        return mcp_generate_slabs(
            input_path=input_path,
            hkls=hkls,
            layers=layers,
            vacuum=vacuum,
            supercell_a=supercell_a,
            supercell_b=supercell_b,
            relax_top_layers=relax_top_layers,
            layer_tolerance=layer_tolerance,
            max_ase_repeats=max_ase_repeats,
            terminations=terminations,
            write_cif=write_cif,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
        )

    @server.tool()
    def read_run_summary(output_dir: str) -> Dict[str, Any]:
        """Read run_manifest.json from a generated output directory."""
        return mcp_read_run_summary(output_dir)

    @server.tool()
    def calculate_surface_energy(
        slab_path: str,
        slab_outcar: str,
        bulk_path: str,
        bulk_energy: Optional[float] = None,
        bulk_outcar: Optional[str] = None,
        chemical_potentials: Optional[Dict[str, float]] = None,
        n_surfaces: int = 2,
    ) -> Dict[str, Any]:
        """Calculate a surface energy from explicit files without writing."""
        return mcp_calculate_surface_energy(
            slab_path,
            slab_outcar,
            bulk_path,
            bulk_energy=bulk_energy,
            bulk_outcar=bulk_outcar,
            chemical_potentials=chemical_potentials,
            n_surfaces=n_surfaces,
        )

    return server


def main() -> int:
    try:
        server = create_server()
    except ImportError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    server.run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
