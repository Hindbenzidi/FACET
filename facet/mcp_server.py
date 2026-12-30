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
    read_outcar_diagnostics,
)
from .hkl import (
    PRESET_HKLS,
    format_hkl,
    hkl_label,
    parse_hkl_selection,
)
from .symmetry import unique_hkls as symmetry_unique_hkls
from .validation import slab_geometry_report


def _allowed_output_roots() -> List[Path]:
    raw = os.environ.get("FACET_MCP_OUTPUT_ROOTS", "").strip()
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
        f"({root_list}). Set FACET_MCP_OUTPUT_ROOTS to permit another location."
    )


def _allowed_read_roots() -> Optional[List[Path]]:
    raw = os.environ.get("FACET_MCP_READ_ROOTS", "").strip()
    if not raw:
        return None
    roots = [
        Path(part).expanduser().resolve()
        for part in raw.split(os.pathsep)
        if part.strip()
    ]
    if not roots:
        raise ValueError("FACET_MCP_READ_ROOTS is set but contains no paths")
    return roots


def _ensure_allowed_read_path(path: str | Path, *, label: str = "Input") -> Path:
    resolved = Path(path).expanduser().resolve()
    roots = _allowed_read_roots()
    if roots is None:
        return resolved
    for root in roots:
        try:
            resolved.relative_to(root)
        except ValueError:
            continue
        return resolved
    root_list = os.pathsep.join(str(root) for root in roots)
    raise ValueError(
        f"{label} path {resolved} is outside allowed MCP read roots "
        f"({root_list}). Set FACET_MCP_READ_ROOTS to permit another location."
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
    checked = _ensure_allowed_read_path(path, label="Structure")
    return inspect_structure(checked)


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
    thickness: Optional[float] = None,
    stoichiometric_only: bool = False,
    chemical_symmetric_only: bool = False,
    stoichiometry_tolerance: float = 1e-6,
    unique_hkls: bool = False,
    min_distance: float = 0.5,
    min_vacuum: float = 5.0,
    oxidation_states: Optional[Dict[str, float]] = None,
    output_dir: str = "ase_surfaces_hkl1",
    dry_run: bool = True,
    force: bool = False,
) -> Dict[str, Any]:
    """Generate slabs, defaulting to dry-run and never executing shell jobs.

    ``hkls`` accepts compact tokens, triplets, or families, e.g.
    ``["211", "-111", "{110}"]``. If omitted, the seven preset HKLs are used.
    When ``dry_run=False`` the output directory must be inside an allowed root
    (current working directory by default or FACET_MCP_OUTPUT_ROOTS).
    """
    if hkls is None:
        parsed_hkls = list(PRESET_HKLS)
    else:
        parsed_hkls = []
        for item in hkls:
            for hkl in parse_hkl_selection(str(item), allow_menu=False):
                if hkl not in parsed_hkls:
                    parsed_hkls.append(hkl)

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
        thickness=thickness,
        stoichiometric_only=stoichiometric_only,
        chemical_symmetric_only=chemical_symmetric_only,
        stoichiometry_tolerance=stoichiometry_tolerance,
        min_distance=min_distance,
        min_vacuum=min_vacuum,
        oxidation_states=dict(oxidation_states or {}),
    )

    if dry_run:
        resolved_output = Path(output_dir).expanduser().resolve()
    else:
        resolved_output = _ensure_allowed_output_dir(output_dir)

    resolved_input = _ensure_allowed_read_path(input_path, label="Input structure")
    bulk = read_bulk(resolved_input)
    if unique_hkls:
        parsed_hkls = symmetry_unique_hkls(bulk, parsed_hkls)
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
        "facet_version": __version__,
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
                "geometry_ok": record["geometry"]["ok"],
                "geometry": record["geometry"],
            }
            for record in result.records
        ],
    }


def mcp_validate_slab(
    path: str,
    *,
    min_distance: float = 0.5,
    min_vacuum: float = 5.0,
    distance_cutoff: float = 5.0,
    layer_tolerance: float = 0.35,
    symmetry_tolerance: float = 1e-5,
    oxidation_states: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    """Validate slab geometry, vacuum, layer symmetry, polarity, and space group."""
    checked = _ensure_allowed_read_path(path, label="Slab")
    atoms = read_bulk(checked)
    report = slab_geometry_report(
        atoms,
        min_distance=min_distance,
        min_vacuum=min_vacuum,
        distance_cutoff=distance_cutoff,
        layer_tolerance=layer_tolerance,
        symmetry_tolerance=symmetry_tolerance,
        oxidation_states=oxidation_states,
    )
    return {"path": str(checked), **report}


def mcp_read_run_summary(output_dir: str) -> Dict[str, Any]:
    """Read ``run_manifest.json`` from a generated output directory."""
    checked = _ensure_allowed_read_path(output_dir, label="Output directory")
    path = checked / "run_manifest.json"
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
    require_converged: bool = False,
) -> Dict[str, Any]:
    """Calculate a surface energy from explicit slab/bulk files, read-only."""
    if (
        bulk_energy is None
        and bulk_outcar is None
        and chemical_potentials is None
    ):
        raise ValueError("Provide bulk_energy, bulk_outcar, or chemical_potentials")

    checked_slab_path = _ensure_allowed_read_path(slab_path, label="Slab structure")
    checked_bulk_path = _ensure_allowed_read_path(bulk_path, label="Bulk structure")
    checked_slab_outcar = _ensure_allowed_read_path(slab_outcar, label="Slab OUTCAR")
    bulk_diagnostics = None
    if bulk_outcar is not None and bulk_energy is None:
        checked_bulk_outcar = _ensure_allowed_read_path(
            bulk_outcar, label="Bulk OUTCAR"
        )
        bulk_diagnostics = read_outcar_diagnostics(checked_bulk_outcar)
        if require_converged and bulk_diagnostics["converged"] is not True:
            raise ValueError(
                "Bulk OUTCAR is not confirmed converged "
                f"(status: {bulk_diagnostics['status']}); "
                "inspect the run or set require_converged=False"
            )
        bulk_energy = bulk_diagnostics["energy_ev"]
    slab = read_bulk(checked_slab_path)
    bulk = read_bulk(checked_bulk_path)
    slab_diagnostics = read_outcar_diagnostics(checked_slab_outcar)
    if require_converged and slab_diagnostics["converged"] is not True:
        raise ValueError(
            "Slab OUTCAR is not confirmed converged "
            f"(status: {slab_diagnostics['status']}); "
            "inspect the run or set require_converged=False"
        )
    slab_energy = slab_diagnostics["energy_ev"]
    result = calculate_surface_energy(
        slab,
        slab_energy,
        bulk=bulk,
        bulk_energy=bulk_energy,
        chemical_potentials=chemical_potentials,
        n_surfaces=n_surfaces,
    )
    payload = asdict(result)
    payload["slab_path"] = str(checked_slab_path)
    payload["slab_outcar"] = str(checked_slab_outcar)
    payload["bulk_path"] = str(checked_bulk_path)
    payload["formula"] = slab.get_chemical_formula()
    payload["slab_outcar_diagnostics"] = slab_diagnostics
    payload["bulk_outcar_diagnostics"] = bulk_diagnostics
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
                "Install with: pip install 'facet[mcp]'"
            ) from exc

    server = ServerClass(
        "facet",
        instructions=(
            "Generate ASE slabs, inspect structures, and validate slab "
            "geometry. Generation defaults to dry_run=True; writes are "
            "restricted to allowed roots. Optional FACET_MCP_READ_ROOTS "
            "restricts input paths when configured. "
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
        thickness: Optional[float] = None,
        stoichiometric_only: bool = False,
        chemical_symmetric_only: bool = False,
        stoichiometry_tolerance: float = 1e-6,
        unique_hkls: bool = False,
        min_distance: float = 0.5,
        min_vacuum: float = 5.0,
        oxidation_states: Optional[Dict[str, float]] = None,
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
            thickness=thickness,
            stoichiometric_only=stoichiometric_only,
            chemical_symmetric_only=chemical_symmetric_only,
            stoichiometry_tolerance=stoichiometry_tolerance,
            unique_hkls=unique_hkls,
            min_distance=min_distance,
            min_vacuum=min_vacuum,
            oxidation_states=oxidation_states,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
        )

    @server.tool()
    def validate_slab(
        path: str,
        min_distance: float = 0.5,
        min_vacuum: float = 5.0,
        distance_cutoff: float = 5.0,
        layer_tolerance: float = 0.35,
        symmetry_tolerance: float = 1e-5,
        oxidation_states: Optional[Dict[str, float]] = None,
    ) -> Dict[str, Any]:
        """Validate slab geometry, vacuum, layers, polarity, and space group."""
        return mcp_validate_slab(
            path,
            min_distance=min_distance,
            min_vacuum=min_vacuum,
            distance_cutoff=distance_cutoff,
            layer_tolerance=layer_tolerance,
            symmetry_tolerance=symmetry_tolerance,
            oxidation_states=oxidation_states,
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
        require_converged: bool = False,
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
            require_converged=require_converged,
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
