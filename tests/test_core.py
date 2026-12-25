import json
import re
from pathlib import Path

import pytest
from ase.io import read, write

from slabgen.core import (
    ConfigError,
    GenerateConfig,
    InputStructureError,
    OutputExistsError,
    generate_slabs,
    inspect_structure,
    read_bulk,
)
from slabgen.hkl import hkl_label


def _config(**overrides):
    values = {
        "layers": 3,
        "vacuum": 12.0,
        "supercell_a": 1,
        "supercell_b": 1,
        "relax_top_layers": 1,
        "terminations": False,
        "write_cif": False,
    }
    values.update(overrides)
    return GenerateConfig(**values)


def test_generate_single_surface_and_metadata(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "slabs"
    result = generate_slabs(
        bulk,
        [(1, 1, 0)],
        output,
        _config(),
        input_path=cu_poscar,
    )

    assert result.ok
    assert result.committed
    assert len(result.records) == 1
    record = result.records[0]
    assert record["hkl"] == [1, 1, 0]
    assert record["hkl_label"] == "110"
    assert record["folder"] == "110"
    assert record["poscar"] == "110/POSCAR"
    assert not Path(record["folder"]).is_absolute()

    slab_dir = output / "110"
    assert (slab_dir / "POSCAR").is_file()
    assert (slab_dir / "summary.json").is_file()
    assert (output / "surface_summary.csv").is_file()
    assert (output / "run_manifest.json").is_file()

    summary = json.loads((slab_dir / "summary.json").read_text())
    assert summary["hkl"] == [1, 1, 0]
    assert summary["natoms"] == len(read(slab_dir / "POSCAR"))
    assert summary["ase_version"]
    assert summary["slabgen_version"]
    assert summary["input_sha256"] == result.manifest["input_sha256"]
    assert summary["selective_dynamics"]["relaxed_layers"] == 1
    assert summary["selective_dynamics"]["fixed_layers"] == 2

    manifest = json.loads((output / "run_manifest.json").read_text())
    assert manifest["surfaces_written"] == 1
    assert manifest["failures"] == []
    assert manifest["hkls_requested"] == [[1, 1, 0]]
    assert manifest["output_dir"] == str(output.resolve())

    text = (slab_dir / "POSCAR").read_text()
    assert "Selective dynamics" in text
    flags = re.findall(r"\s+([TF])\s+([TF])\s+([TF])\s*$", text, re.M)
    assert flags
    assert sum(1 for row in flags if row == ("F", "F", "F")) > 0
    assert sum(1 for row in flags if row == ("T", "T", "T")) > 0

    atoms = read(slab_dir / "POSCAR")
    z_span = float(atoms.positions[:, 2].max() - atoms.positions[:, 2].min())
    assert float(atoms.cell[2, 2]) - z_span == pytest.approx(12.0, abs=1e-4)


def test_zero_relaxed_layers_fixes_all_layers(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "slabs"
    result = generate_slabs(
        bulk,
        [(1, 0, 0)],
        output,
        _config(layers=2, relax_top_layers=0),
    )
    record = result.records[0]
    assert record["selective_dynamics"]["relaxed_layers"] == 0
    assert record["selective_dynamics"]["fixed_layers"] == 2
    text = (output / "100" / "POSCAR").read_text()
    flags = re.findall(r"\s+([TF])\s+([TF])\s+([TF])\s*$", text, re.M)
    assert flags
    assert all(row == ("F", "F", "F") for row in flags)


def test_all_relaxed_layers_omits_selective_dynamics(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "slabs"
    result = generate_slabs(
        bulk,
        [(1, 0, 0)],
        output,
        _config(layers=2, relax_top_layers=2),
    )
    record = result.records[0]
    assert record["selective_dynamics"]["relaxed_layers"] == 2
    assert record["selective_dynamics"]["fixed_layers"] == 0
    text = (output / "100" / "POSCAR").read_text()
    assert "Selective dynamics" not in text


def test_supercell_scales_atom_count_and_area(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    base = generate_slabs(
        bulk, [(1, 0, 0)], tmp_path / "base", _config(supercell_a=1, supercell_b=1)
    )
    doubled = generate_slabs(
        bulk, [(1, 0, 0)], tmp_path / "double", _config(supercell_a=2, supercell_b=2)
    )
    assert doubled.records[0]["natoms"] == base.records[0]["natoms"] * 4
    assert doubled.records[0]["surface_area_angstrom2"] == pytest.approx(
        base.records[0]["surface_area_angstrom2"] * 4
    )
    assert doubled.records[0]["supercell_a"] == 2
    assert doubled.records[0]["supercell_b"] == 2


def test_terminations_are_unique_and_written(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "terms"
    result = generate_slabs(
        bulk,
        [(1, 1, 1)],
        output,
        _config(layers=2, terminations=True, relax_top_layers=1),
    )
    assert result.ok
    assert result.records
    keys = [record["termination_key"] for record in result.records]
    assert len(keys) == len(set(keys))
    term_dirs = sorted((output / "111").glob("term_*"))
    assert len(term_dirs) == len(result.records)
    for index, record in enumerate(result.records, start=1):
        assert record["termination_index"] == index
        assert record["folder"] == f"111/term_{index:02d}"
        assert (output / record["folder"] / "POSCAR").is_file()
        assert record["termination_key"]


def test_write_cif(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "cif"
    result = generate_slabs(
        bulk, [(1, 0, 0)], output, _config(write_cif=True)
    )
    record = result.records[0]
    assert record["cif"] == "100/slab.cif"
    assert (output / "100" / "slab.cif").is_file()
    assert len(read(output / "100" / "slab.cif")) > 0


def test_dry_run_does_not_write(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "dry"
    result = generate_slabs(
        bulk, [(1, 1, 1)], output, _config(), dry_run=True
    )
    assert result.ok
    assert result.dry_run
    assert not result.committed
    assert not output.exists()
    assert len(result.records) == 1
    assert result.manifest["dry_run"] is True
    assert result.manifest["surfaces_written"] == 0
    assert result.manifest["surfaces_planned"] == 1


def test_overwrite_requires_force_and_removes_stale_files(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "out"
    generate_slabs(bulk, [(1, 0, 0)], output, _config())
    stale = output / "stale.txt"
    stale.write_text("old")

    with pytest.raises(OutputExistsError, match="not empty"):
        generate_slabs(bulk, [(1, 1, 1)], output, _config())

    assert stale.is_file()
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert manifest["hkls_requested"] == [[1, 0, 0]]

    result = generate_slabs(bulk, [(1, 1, 1)], output, _config(), force=True)
    assert result.ok
    assert not stale.exists()
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert manifest["hkls_requested"] == [[1, 1, 1]]
    assert not (output / "100").exists()
    assert (output / "111" / "POSCAR").is_file()
    assert not list(tmp_path.glob(f".{output.name}.tmp-*"))
    assert not list(tmp_path.glob(f".{output.name}.backup-*"))


def test_empty_existing_output_directory_is_allowed(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "empty"
    output.mkdir()
    result = generate_slabs(bulk, [(1, 0, 0)], output, _config())
    assert result.ok
    assert (output / "100" / "POSCAR").is_file()


def test_partial_generation_failure_is_reported(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    output = tmp_path / "fail"
    config = _config(layers=100, max_ase_repeats=1)
    result = generate_slabs(bulk, [(1, 0, 0), (1, 1, 1)], output, config)
    assert not result.ok
    assert result.records == []
    assert len(result.failures) == 2
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert len(manifest["failures"]) == 2
    assert manifest["surfaces_written"] == 0
    assert (output / "surface_summary.csv").is_file()


def test_refuses_current_working_directory(cu_poscar, tmp_path, monkeypatch):
    bulk = read_bulk(cu_poscar)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ConfigError, match="current working directory"):
        generate_slabs(bulk, [(1, 0, 0)], tmp_path, _config(), force=True)


def test_refuses_force_when_input_lives_inside_output(cu_poscar, tmp_path):
    output = tmp_path / "calc"
    output.mkdir()
    input_path = output / "POSCAR"
    bulk = read_bulk(cu_poscar)
    write(str(input_path), bulk, format="vasp")
    with pytest.raises(ConfigError, match="inside --output-dir"):
        generate_slabs(
            bulk,
            [(1, 0, 0)],
            output,
            _config(),
            force=True,
            input_path=input_path,
        )


def test_config_validation():
    with pytest.raises(ConfigError):
        GenerateConfig(layers=0)
    with pytest.raises(ConfigError):
        GenerateConfig(vacuum=0)
    with pytest.raises(ConfigError):
        GenerateConfig(vacuum=float("nan"))
    with pytest.raises(ConfigError):
        GenerateConfig(supercell_a=0)
    with pytest.raises(ConfigError):
        GenerateConfig(relax_top_layers=-1)
    with pytest.raises(ConfigError):
        GenerateConfig(layer_tolerance=0)
    with pytest.raises(ConfigError):
        GenerateConfig(max_ase_repeats=0)


def test_invalid_input_structures(cu_poscar, tmp_path):
    with pytest.raises(InputStructureError, match="not found"):
        read_bulk(tmp_path / "missing.vasp")

    empty = tmp_path / "empty.vasp"
    empty.write_text("")
    with pytest.raises(InputStructureError, match="Could not read"):
        read_bulk(empty)

    molecule = tmp_path / "molecule.xyz"
    from ase import Atoms

    Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]]).write(molecule)
    with pytest.raises(InputStructureError, match="3D periodic cell"):
        read_bulk(molecule)


def test_generate_rejects_zero_hkl_and_empty_selection(cu_poscar, tmp_path):
    bulk = read_bulk(cu_poscar)
    with pytest.raises(ConfigError):
        generate_slabs(bulk, [(0, 0, 0)], tmp_path / "a", _config())
    with pytest.raises(ConfigError):
        generate_slabs(bulk, [], tmp_path / "b", _config())


def test_inspect_structure(cu_poscar):
    info = inspect_structure(cu_poscar)
    assert info["natoms"] == 4
    assert info["composition"] == {"Cu": 4}
    assert info["elements"] == ["Cu"]
    assert info["volume_angstrom3"] == pytest.approx(3.6**3)
    assert len(info["cell_angstrom"]) == 3


def test_multi_digit_hkl_uses_safe_label():
    assert hkl_label((1, 0, 0)) != hkl_label((10, 0, 1))
    # Only parser/naming is exercised for very high-index cells here.
    assert hkl_label((10, 0, 1)) == "h10_k0_l1"
