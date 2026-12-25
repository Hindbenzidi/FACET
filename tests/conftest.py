from pathlib import Path

import pytest
from ase.build import bulk


@pytest.fixture
def cu_poscar(tmp_path: Path) -> Path:
    path = tmp_path / "POSCAR"
    bulk("Cu", "fcc", a=3.6, cubic=True).write(path, format="vasp")
    return path
