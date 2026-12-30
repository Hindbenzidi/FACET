
import asyncio

import pytest
from ase import Atoms
from ase.io import write

from facet.mcp_server import (
    mcp_calculate_surface_energy,
    mcp_generate_slabs,
    mcp_inspect_structure,
    mcp_list_surfaces,
    mcp_read_run_summary,
    mcp_validate_slab,
)


def test_mcp_list_surfaces():
    surfaces = mcp_list_surfaces()
    assert len(surfaces) == 7
    assert surfaces[0] == {"hkl": [0, 0, 1], "label": "001", "readable": "(0, 0, 1)"}


def test_create_server_when_mcp_installed():
    pytest.importorskip("mcp")
    from facet.mcp_server import create_server

    server = create_server()
    tools = asyncio.run(server.list_tools())
    names = {tool.name for tool in tools}
    assert names == {
        "list_surfaces",
        "inspect_structure",
        "generate_slabs",
        "validate_slab",
        "read_run_summary",
        "calculate_surface_energy",
    }


def test_mcp_inspect_structure(cu_poscar):
    info = mcp_inspect_structure(str(cu_poscar))
    assert info["formula"] == "Cu4"
    assert info["natoms"] == 4


def test_mcp_generate_defaults_to_dry_run(cu_poscar, tmp_path):
    output = tmp_path / "out"
    result = mcp_generate_slabs(
        str(cu_poscar),
        ["111"],
        layers=2,
        output_dir=str(output),
    )
    assert result["dry_run"] is True
    assert result["committed"] is False
    assert result["surfaces_planned"] == 1
    assert result["surfaces"][0]["hkl"] == [1, 1, 1]
    assert result["surfaces"][0]["natoms"] > 0
    assert "selective_dynamics" in result["surfaces"][0]
    assert "geometry" in result["surfaces"][0]
    assert result["surfaces"][0]["geometry"]["ok"] is True
    assert not output.exists()


def test_mcp_generate_respects_allowed_roots(cu_poscar, tmp_path, monkeypatch):
    allowed = tmp_path / "allowed"
    allowed.mkdir()
    monkeypatch.setenv("FACET_MCP_OUTPUT_ROOTS", str(allowed))

    outside = tmp_path / "outside"
    with pytest.raises(ValueError, match="outside allowed MCP output roots"):
        mcp_generate_slabs(
            str(cu_poscar),
            ["100"],
            layers=2,
            output_dir=str(outside),
            dry_run=False,
        )

    inside = allowed / "slabs"
    result = mcp_generate_slabs(
        str(cu_poscar),
        ["100"],
        layers=2,
        output_dir=str(inside),
        dry_run=False,
    )
    assert result["committed"] is True
    assert (inside / "100" / "POSCAR").is_file()


def test_mcp_read_run_summary(cu_poscar, tmp_path, monkeypatch):
    monkeypatch.setenv("FACET_MCP_OUTPUT_ROOTS", str(tmp_path))
    output = tmp_path / "out"
    mcp_generate_slabs(
        str(cu_poscar),
        ["100"],
        layers=2,
        output_dir=str(output),
        dry_run=False,
    )
    payload = mcp_read_run_summary(str(output))
    assert payload["manifest"]["hkls_requested"] == [[1, 0, 0]]
    assert payload["manifest"]["surfaces_written"] == 1
    with pytest.raises(FileNotFoundError):
        mcp_read_run_summary(str(tmp_path / "missing"))


def test_mcp_calculate_surface_energy(tmp_path):
    bulk = Atoms(
        "Cu4",
        positions=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
        cell=[[4, 0, 0], [0, 4, 0], [0, 0, 4]],
    )
    slab = Atoms(
        "Cu2",
        positions=[[0, 0, 0], [1, 1, 1]],
        cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
    )
    bulk_path = tmp_path / "bulk.vasp"
    slab_path = tmp_path / "CONTCAR"
    write(str(bulk_path), bulk, format="vasp")
    write(str(slab_path), slab, format="vasp")
    outcar = tmp_path / "OUTCAR"
    outcar.write_text("  free  energy   TOTEN  =   -7.0 eV\n")

    payload = mcp_calculate_surface_energy(
        str(slab_path),
        str(outcar),
        str(bulk_path),
        bulk_energy=-16.0,
    )
    assert payload["method"] == "bulk_reference"
    assert payload["formula"] == "Cu2"
    assert payload["surface_energy_ev_a2"] == pytest.approx(1.0 / 12.0)
    assert payload["slab_outcar_diagnostics"]["status"] == "incomplete"

    with pytest.raises(ValueError, match="not confirmed converged"):
        mcp_calculate_surface_energy(
            str(slab_path),
            str(outcar),
            str(bulk_path),
            bulk_energy=-16.0,
            require_converged=True,
        )


def test_mcp_validate_slab_and_read_roots(cu_poscar, tmp_path, monkeypatch):
    payload = mcp_validate_slab(
        str(cu_poscar),
        oxidation_states={"Cu": 0},
        min_vacuum=0.0,
    )
    assert payload["path"] == str(cu_poscar.resolve())
    assert payload["checks"]["geometry"] is True
    assert payload["polarity"]["classification"] == "nonpolar"

    monkeypatch.setenv("FACET_MCP_READ_ROOTS", str(tmp_path / "allowed"))
    (tmp_path / "allowed").mkdir()
    with pytest.raises(ValueError, match="outside allowed MCP read roots"):
        mcp_validate_slab(str(cu_poscar))


def test_mcp_generate_unique_hkls(cu_poscar, tmp_path):
    pytest.importorskip("spglib")
    result = mcp_generate_slabs(
        str(cu_poscar),
        ["100", "010", "110", "111"],
        unique_hkls=True,
        dry_run=True,
        output_dir=str(tmp_path / "unused"),
    )
    assert [surface["hkl"] for surface in result["surfaces"]] == [
        [1, 0, 0],
        [1, 1, 0],
        [1, 1, 1],
    ]
    assert result["surfaces_planned"] == 3
