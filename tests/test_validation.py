import json
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk

from facet.cli import main as cli_main
from facet.core import GenerateConfig, generate_slabs
from facet.symmetry import hkl_orbits, spacegroup_summary, unique_hkls
from facet.validation import (
    assess_layer_polarity,
    parse_oxidation_states,
    slab_geometry_report,
)
from facet.validation import main as validate_main


@pytest.fixture
def cu_bulk():
    return bulk("Cu", "fcc", a=3.6, cubic=True)


def _generate_cu(tmp_path: Path, cu_bulk, **config_kwargs):
    output = tmp_path / "surfaces"
    config = GenerateConfig(layers=4, vacuum=15.0, write_cif=True, **config_kwargs)
    result = generate_slabs(cu_bulk, [(1, 1, 0)], output, config)
    return output, result


def test_generated_slab_has_geometry_report(tmp_path, cu_bulk):
    output, result = _generate_cu(tmp_path, cu_bulk)
    record = result.records[0]
    report = record["geometry"]
    assert report["formula"] == "Cu8"
    assert report["checks"]["finite_geometry"] is True
    assert report["checks"]["nondegenerate_cell"] is True
    assert report["checks"]["minimum_distance"] is True
    assert report["checks"]["vacuum"] is True
    assert report["checks"]["geometry"] is True
    assert report["ok"] is True
    assert report["minimum_interatomic_distance_angstrom"] == pytest.approx(
        2.5456, rel=1e-3
    )
    assert report["vacuum_thickness_angstrom"] == pytest.approx(15.0, abs=0.5)
    assert report["layer_sequence_bottom_to_top"] == ["Cu2", "Cu2", "Cu2", "Cu2"]
    assert report["chemical_top_bottom_symmetric"] is True
    assert report["polarity"]["status"] == "unavailable"
    assert report["symmetry"]["available"] is True
    assert report["symmetry"]["number"] > 0
    summary = json.loads((output / "110" / "summary.json").read_text())
    assert summary["geometry"]["ok"] is True
    csv_text = (output / "surface_summary.csv").read_text()
    assert "geometry_ok" in csv_text
    assert "polarity_status" in csv_text


def test_validation_detects_overlap_and_low_vacuum():
    atoms = Atoms(
        "Cu2",
        positions=[[0, 0, 0], [0.1, 0, 0.0]],
        cell=[3.6, 3.6, 1.0],
        pbc=True,
    )
    atoms.new_array("surface_layer", np.array([0, 1]))
    report = slab_geometry_report(
        atoms,
        min_distance=0.5,
        min_vacuum=5.0,
        include_symmetry=False,
    )
    assert report["minimum_interatomic_distance_angstrom"] == pytest.approx(0.1)
    assert report["checks"]["minimum_distance"] is False
    assert report["checks"]["geometry"] is False
    assert report["checks"]["vacuum"] is False
    assert report["ok"] is False


def test_chemical_symmetry_is_sequence_not_geometric_spacegroup():
    atoms = Atoms(
        "SrTiO",
        positions=[
            [0, 0, 0],       # Sr layer
            [1, 0, 1],       # Ti layer
            [1, 0, 3.5],     # TiO2-like top layer
        ],
        cell=[3.9, 3.9, 20.0],
        pbc=True,
    )
    atoms.new_array("surface_layer", np.array([0, 1, 2]))
    report = slab_geometry_report(
        atoms,
        layer_tolerance=0.35,
        include_symmetry=False,
        oxidation_states={"Sr": 2, "Ti": 4, "O": -2},
    )
    assert report["layer_sequence_bottom_to_top"] == ["Sr", "Ti", "O"]
    assert report["chemical_top_bottom_symmetric"] is False
    assert report["polarity"]["status"] == "assessed"


def test_polarity_assessment_requires_complete_oxidation_states():
    atoms = Atoms(
        "SrO",
        positions=[[0, 0, 0], [0, 0, 4.0]],
        cell=[3.9, 3.9, 20.0],
        pbc=True,
    )
    atoms.new_array("surface_layer", np.array([0, 0]))
    missing = assess_layer_polarity(atoms, oxidation_states={"Sr": 2})
    assert missing["status"] == "unavailable"
    assert "O" in missing["reason"]

    neutral = assess_layer_polarity(atoms, oxidation_states={"Sr": 2, "O": -2})
    assert neutral["status"] == "assessed"
    assert neutral["classification"] == "nonpolar"
    assert [layer["formal_charge"] for layer in neutral["layers_bottom_to_top"]] == [
        0.0,
    ]

    polar = assess_layer_polarity(atoms[:1], oxidation_states={"Sr": 2})
    assert polar["classification"] == "polar"
    assert polar["layers_bottom_to_top"][0]["charge_neutral"] is False


def test_unique_hkls_and_orbits_for_cubic_crystal(cu_bulk):
    pytest.importorskip("spglib")
    requested = [(1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)]
    unique = unique_hkls(cu_bulk, requested)
    assert unique == [(1, 0, 0), (1, 1, 0), (1, 1, 1)]
    orbits = hkl_orbits(cu_bulk, requested)
    assert [item["representative"] for item in orbits] == [list(hkl) for hkl in unique]
    assert len(orbits[0]["orbit"]) == 6
    assert len(orbits[1]["orbit"]) == 12
    assert len(orbits[2]["orbit"]) == 8
    summary = spacegroup_summary(cu_bulk)
    assert summary["international"] == "Fm-3m"
    assert summary["number"] == 225


def test_cli_unique_hkls_reduces_preset_surfaces(tmp_path, cu_poscar):
    pytest.importorskip("spglib")
    output = tmp_path / "unique"
    assert cli_main([str(cu_poscar), "-o", str(output), "--all", "--unique-hkls"]) == 0
    dirs = sorted(path.name for path in output.iterdir() if path.is_dir())
    assert dirs == ["001", "011", "111"]


def test_cli_oxidation_state_and_validation_flags(tmp_path, cu_poscar):
    output = tmp_path / "with_oxidation"
    assert (
        cli_main(
            [
                str(cu_poscar),
                "-o",
                str(output),
                "--hkl",
                "1",
                "0",
                "0",
                "--layers",
                "3",
                "--oxidation-state",
                "Cu=0",
            ]
        )
        == 0
    )
    summary = json.loads((output / "100" / "summary.json").read_text())
    assert summary["geometry"]["polarity"]["status"] == "assessed"
    assert summary["geometry"]["polarity"]["classification"] == "nonpolar"


def test_validate_cli_outputs_json(tmp_path, cu_poscar, capsys):
    output = tmp_path / "slab"
    assert cli_main([str(cu_poscar), "-o", str(output), "--hkl", "1", "1", "1"]) == 0
    capsys.readouterr()
    code = validate_main(
        [str(output / "111" / "POSCAR"), "--json", "--oxidation-state", "Cu=0"]
    )
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is True
    assert payload["polarity"]["classification"] == "nonpolar"
    assert payload["layer_count"] == 4


def test_parse_oxidation_states_errors():
    assert parse_oxidation_states(["Ti=4", "O=-2"]) == {"Ti": 4.0, "O": -2.0}
    with pytest.raises(ValueError):
        parse_oxidation_states(["Ti"])
    with pytest.raises(ValueError):
        parse_oxidation_states(["=2"])
    with pytest.raises(ValueError):
        parse_oxidation_states(["Ti=nan"])


def test_failed_geometry_is_not_written(tmp_path):
    overlapping_bulk = bulk("Cu", "fcc", a=1.0, cubic=True)
    output = tmp_path / "bad"
    result = generate_slabs(
        overlapping_bulk,
        [(1, 0, 0)],
        output,
        GenerateConfig(layers=2, min_distance=0.8),
    )
    assert result.failures
    assert "geometry" in result.failures[0]["error"]
    assert not (output / "100" / "POSCAR").exists()


def test_thickness_grows_layers_beyond_minimum(tmp_path, cu_bulk):
    output = tmp_path / "thick"
    result = generate_slabs(
        cu_bulk,
        [(1, 0, 0)],
        output,
        GenerateConfig(layers=2, thickness=12.0, max_ase_repeats=12),
    )
    assert not result.failures
    record = result.records[0]
    assert record["layers_requested"] == 2
    assert record["layers_used"] > 2
    assert record["selective_dynamics"]["n_layers"] == record["layers_used"]
    assert record["geometry"]["atomic_thickness_angstrom"] >= 12.0 - 1e-6
    assert (output / "100" / "POSCAR").is_file()


def test_unreachable_thickness_is_reported(tmp_path, cu_bulk):
    output = tmp_path / "impossible"
    result = generate_slabs(
        cu_bulk,
        [(1, 0, 0)],
        output,
        GenerateConfig(layers=2, thickness=500.0, max_ase_repeats=2),
    )
    assert result.failures
    assert "thickness" in result.failures[0]["error"]
    assert not (output / "100" / "POSCAR").exists()


def test_stoichiometry_and_chemical_symmetry_filters(tmp_path, cu_poscar):
    from facet.core import (
        chemical_sequence_symmetric,
        composition_is_stoichiometric,
    )

    cu_bulk = bulk("Cu", "fcc", a=3.6, cubic=True)
    assert composition_is_stoichiometric(cu_bulk.copy(), cu_bulk)
    slab = bulk("Cu", "fcc", a=3.6, cubic=True)
    slab[0].symbol = "O"
    assert not composition_is_stoichiometric(slab, cu_bulk)
    assert chemical_sequence_symmetric(["Sr", "O", "Sr"])
    assert not chemical_sequence_symmetric(["Sr", "O"])
    assert chemical_sequence_symmetric([])

    output = tmp_path / "filtered"
    assert (
        cli_main(
            [
                str(cu_poscar),
                "-o",
                str(output),
                "--hkl",
                "1",
                "0",
                "0",
                "--terminations",
                "--stoichiometric",
                "--chemical-symmetric",
            ]
        )
        == 0
    )
    assert list(output.glob("100/term_*/POSCAR"))
