import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "slab_run.sh"


def _templates(work: Path) -> None:
    (work / "INCAR").write_text("ENCUT = 400\n")
    (work / "KPOINTS").write_text("Gamma\n")
    (work / "run.sh").write_text("#!/usr/bin/env bash\nprintf ran > ran.txt\n")


def test_slab_run_refuses_missing_potcar_before_copying(tmp_path):
    _templates(tmp_path)
    slab_dir = tmp_path / "slabs" / "100"
    slab_dir.mkdir(parents=True)
    (slab_dir / "POSCAR").write_text("placeholder\n")

    result = subprocess.run(
        [str(SCRIPT), str(tmp_path / "slabs"), "bash", "run.sh"],
        cwd=tmp_path,
        text=True,
        capture_output=True,
    )
    assert result.returncode == 1
    assert "POTCAR is missing" in result.stderr
    assert not (slab_dir / "INCAR").exists()
    assert not (slab_dir / "ran.txt").exists()


def test_slab_run_dry_run_never_modifies(tmp_path):
    _templates(tmp_path)
    slab_dir = tmp_path / "slabs" / "100"
    slab_dir.mkdir(parents=True)
    (slab_dir / "POSCAR").write_text("placeholder\n")

    result = subprocess.run(
        [str(SCRIPT), "--dry-run", str(tmp_path / "slabs"), "bash", "run.sh"],
        cwd=tmp_path,
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0
    assert "dry-run" in result.stdout
    assert not (slab_dir / "INCAR").exists()


def test_slab_run_copies_templates_and_runs_when_potcar_exists(tmp_path):
    _templates(tmp_path)
    slab_dir = tmp_path / "slabs" / "100"
    slab_dir.mkdir(parents=True)
    (slab_dir / "POSCAR").write_text("placeholder\n")
    (slab_dir / "POTCAR").write_text("user provided\n")

    result = subprocess.run(
        [str(SCRIPT), str(tmp_path / "slabs"), "bash", "run.sh"],
        cwd=tmp_path,
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0
    assert (slab_dir / "INCAR").read_text() == "ENCUT = 400\n"
    assert (slab_dir / "KPOINTS").is_file()
    assert (slab_dir / "run.sh").is_file()
    assert (slab_dir / "POTCAR").read_text() == "user provided\n"
    assert (slab_dir / "ran.txt").read_text() == "ran"
