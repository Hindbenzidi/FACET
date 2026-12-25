import builtins
import json

import pytest

from slabgen.cli import main


def test_cli_single_hkl(cu_poscar, tmp_path, capsys):
    output = tmp_path / "slabs"
    code = main(
        [
            str(cu_poscar),
            "-o",
            str(output),
            "--hkl",
            "1",
            "0",
            "0",
            "--layers",
            "2",
        ]
    )
    assert code == 0
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert manifest["hkls_requested"] == [[1, 0, 0]]
    assert (output / "100" / "POSCAR").is_file()
    captured = capsys.readouterr()
    assert "Surfaces written: 1" in captured.out


def test_cli_interactive_triplet_regression(cu_poscar, tmp_path, monkeypatch):
    output = tmp_path / "interactive"
    monkeypatch.setattr(builtins, "input", lambda prompt="": "2,1,1")
    code = main(
        [str(cu_poscar), "-o", str(output), "--layers", "2"]
    )
    assert code == 0
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert manifest["hkls_requested"] == [[2, 1, 1]]
    assert (output / "211" / "POSCAR").is_file()
    assert not (output / "010").exists()
    assert not (output / "001").exists()


def test_cli_mixed_hkls_families(cu_poscar, tmp_path):
    output = tmp_path / "mixed"
    code = main(
        [
            str(cu_poscar),
            "-o",
            str(output),
            "--hkls",
            "-1 1 0,{100}",
            "--layers",
            "2",
        ]
    )
    assert code == 0
    manifest = json.loads((output / "run_manifest.json").read_text())
    requested = manifest["hkls_requested"]
    assert requested[0] == [-1, 1, 0]
    assert [1, 0, 0] in requested
    assert len(requested) == len({tuple(item) for item in requested})
    assert len(requested) == 7


def test_cli_all_presets(cu_poscar, tmp_path):
    output = tmp_path / "all"
    code = main([str(cu_poscar), "-o", str(output), "--all", "--layers", "2"])
    assert code == 0
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert len(manifest["hkls_requested"]) == 7
    assert manifest["surfaces_written"] == 7
    assert manifest["failures"] == []


def test_cli_dry_run(cu_poscar, tmp_path, capsys):
    output = tmp_path / "dry"
    code = main(
        [
            str(cu_poscar),
            "-o",
            str(output),
            "--hkl",
            "1",
            "1",
            "1",
            "--dry-run",
        ]
    )
    assert code == 0
    assert not output.exists()
    assert "Dry run: no files written" in capsys.readouterr().out


def test_cli_overwrite_protection_and_force(cu_poscar, tmp_path):
    output = tmp_path / "out"
    args = [str(cu_poscar), "-o", str(output), "--hkl", "1", "0", "0"]
    assert main(args) == 0
    assert main(args) == 1
    assert main([*args, "--force"]) == 0


def test_cli_invalid_hkl_and_missing_input(cu_poscar, tmp_path, capsys):
    output = tmp_path / "bad"
    assert main([str(cu_poscar), "-o", str(output), "--hkl", "0", "0", "0"]) == 1
    assert "all zero" in capsys.readouterr().err

    assert main([str(tmp_path / "missing.vasp"), "-o", str(output)]) == 1
    assert "not found" in capsys.readouterr().err


def test_cli_invalid_config(cu_poscar, tmp_path, capsys):
    output = tmp_path / "badconfig"
    assert main([str(cu_poscar), "-o", str(output), "--vacuum", "-2"]) == 1
    assert "vacuum" in capsys.readouterr().err
    assert main([str(cu_poscar), "-o", str(output), "--layers", "0"]) == 1
    assert "layers" in capsys.readouterr().err


def test_cli_mutually_exclusive_modes(cu_poscar, tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        main([str(cu_poscar), "--all", "--hkl", "1", "1", "1"])
    assert excinfo.value.code == 2


def test_cli_partial_failure_exit_code(cu_poscar, tmp_path, capsys):
    output = tmp_path / "partial"
    code = main(
        [
            str(cu_poscar),
            "-o",
            str(output),
            "--hkl",
            "1",
            "0",
            "0",
            "--layers",
            "100",
            "--max-ase-repeats",
            "1",
        ]
    )
    assert code == 2
    captured = capsys.readouterr()
    assert "Surfaces written: 0" in captured.out
    assert "Failures: 1" in captured.err
    assert (output / "run_manifest.json").is_file()
