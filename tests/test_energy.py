import json

import pytest
from ase import Atoms
from ase.io import write

from facet.energy import (
    EV_A2_TO_MJ_M2,
    analyze_slab_directories,
    calculate_surface_energy,
    main,
    read_total_energy,
    write_results_csv,
)


def _slab():
    return Atoms(
        "Cu2",
        positions=[[0, 0, 0], [1, 1, 1]],
        cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
        pbc=[True, True, False],
    )


def _bulk():
    return Atoms(
        "Cu4",
        positions=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
        cell=[[4, 0, 0], [0, 4, 0], [0, 0, 4]],
        pbc=True,
    )


def _outcar(energy):
    return (
        "  free  energy   TOTEN  =      -100.000000 eV\n"
        f"  free  energy   TOTEN  =      {energy:.6f} eV\n"
    )


def test_read_total_energy_takes_last_value(tmp_path):
    path = tmp_path / "OUTCAR"
    path.write_text(_outcar(-12.345))
    assert read_total_energy(path) == pytest.approx(-12.345)


def test_read_total_energy_missing(tmp_path):
    path = tmp_path / "OUTCAR"
    path.write_text("no energy here\n")
    with pytest.raises(ValueError, match="No 'free energy TOTEN'"):
        read_total_energy(path)
    with pytest.raises(ValueError, match="OUTCAR not found"):
        read_total_energy(tmp_path / "missing")


def test_calculate_stoichiometric_surface_energy():
    result = calculate_surface_energy(
        _slab(),
        -7.0,
        bulk=_bulk(),
        bulk_energy=-16.0,
    )
    expected_ev_a2 = (-7.0 - 2 * (-4.0)) / (2 * 6.0)
    assert result.area_angstrom2 == pytest.approx(6.0)
    assert result.method == "bulk_reference"
    assert result.surface_energy_ev_a2 == pytest.approx(expected_ev_a2)
    assert result.surface_energy_mj_m2 == pytest.approx(
        expected_ev_a2 * EV_A2_TO_MJ_M2
    )
    assert result.bulk_energy_per_atom_ev == pytest.approx(-4.0)
    assert result.slab_stoichiometry == {"Cu": 2}


def test_calculate_surface_energy_rejects_non_stoichiometric_without_mu():
    slab = Atoms(
        "CuAu",
        positions=[[0, 0, 0], [1, 1, 1]],
        cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
    )
    with pytest.raises(ValueError, match="not stoichiometric"):
        calculate_surface_energy(slab, -9.0, bulk=_bulk(), bulk_energy=-16.0)


def test_calculate_surface_energy_with_chemical_potentials():
    slab = Atoms(
        "CuAu",
        positions=[[0, 0, 0], [1, 1, 1]],
        cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
    )
    result = calculate_surface_energy(
        slab,
        -9.5,
        chemical_potentials={"Cu": -4.0, "Au": -5.0},
    )
    expected = (-9.5 - (-4.0 - 5.0)) / (2 * 6.0)
    assert result.method == "chemical_potentials"
    assert result.surface_energy_ev_a2 == pytest.approx(expected)
    assert result.bulk_energy_per_atom_ev is None


def test_calculate_surface_energy_missing_chemical_potential():
    with pytest.raises(ValueError, match="missing for: Au"):
        calculate_surface_energy(
            Atoms(
                "CuAu",
                positions=[[0, 0, 0], [1, 1, 1]],
                cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
            ),
            -9.5,
            chemical_potentials={"Cu": -4.0},
        )


def test_calculate_surface_energy_input_validation():
    with pytest.raises(ValueError, match="Bulk structure is required"):
        calculate_surface_energy(_slab(), -7.0)
    with pytest.raises(ValueError, match="Bulk total energy is required"):
        calculate_surface_energy(_slab(), -7.0, bulk=_bulk())
    with pytest.raises(ValueError, match="n_surfaces"):
        calculate_surface_energy(
            _slab(), -7.0, bulk=_bulk(), bulk_energy=-16.0, n_surfaces=0
        )
    with pytest.raises(ValueError, match="Surface area"):
        calculate_surface_energy(
            _slab(), -7.0, bulk=_bulk(), bulk_energy=-16.0, area=0
        )


def _write_calc(base, name, slab, energy):
    directory = base / name
    directory.mkdir(parents=True)
    write(str(directory / "CONTCAR"), slab, format="vasp")
    (directory / "OUTCAR").write_text(_outcar(energy))
    return directory


def test_analyze_slab_directories_and_cli(tmp_path, capsys):
    base = tmp_path / "calculations"
    _write_calc(base, "111", _slab(), -7.0)
    _write_calc(base, "nested/211/term_01", _slab(), -7.5)
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")

    rows = analyze_slab_directories(
        base, bulk_path, bulk_energy=-16.0
    )
    assert [row["path"] for row in rows] == ["111", "nested/211/term_01"]
    assert all(row["status"] == "ok" for row in rows)
    assert rows[0]["surface_energy_ev_a2"] == pytest.approx(1.0 / 12.0)

    csv_path = tmp_path / "results.csv"
    json_path = tmp_path / "results.json"
    code = main(
        [
            str(base),
            "--bulk",
            str(bulk_path),
            "--bulk-energy",
            "-16",
            "--csv",
            str(csv_path),
            "--json",
            str(json_path),
        ]
    )
    assert code == 0
    assert csv_path.is_file()
    assert json_path.is_file()
    payload = json.loads(json_path.read_text())
    assert len(payload["results"]) == 2
    assert payload["results"][0]["surface_energy_ev_a2"] is not None
    assert payload["results"][0]["surface_energy_mj_m2"] is not None
    captured = capsys.readouterr()
    assert "Surface energy analysis" in captured.out
    assert "Wrote CSV" in captured.out


def test_analyze_reports_missing_contcar_and_missing_outcar(tmp_path):
    base = tmp_path / "calculations"
    calc = base / "missing_contcar"
    calc.mkdir(parents=True)
    (calc / "OUTCAR").write_text(_outcar(-7.0))
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")

    rows = analyze_slab_directories(base, bulk_path, bulk_energy=-16.0)
    assert len(rows) == 1
    assert rows[0]["status"] == "error"
    assert "CONTCAR not found" in rows[0]["error"]

    empty = tmp_path / "empty"
    empty.mkdir()
    assert analyze_slab_directories(empty, bulk_path, bulk_energy=-16.0) == []
    assert main([str(empty), "--bulk", str(bulk_path), "--bulk-energy", "-16"]) == 1


def test_analyze_cli_partial_error_exit_code(tmp_path):
    base = tmp_path / "calculations"
    _write_calc(base, "good", _slab(), -7.0)
    bad = base / "bad"
    bad.mkdir(parents=True)
    (bad / "OUTCAR").write_text(_outcar(-7.0))
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")
    code = main([str(base), "--bulk", str(bulk_path), "--bulk-energy", "-16"])
    assert code == 2


def test_analyze_with_chemical_potentials_cli(tmp_path):
    base = tmp_path / "calculations"
    slab = Atoms(
        "CuAu",
        positions=[[0, 0, 0], [1, 1, 1]],
        cell=[[2, 0, 0], [0, 3, 0], [0, 0, 10]],
    )
    _write_calc(base, "cuau", slab, -9.5)
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")
    code = main(
        [
            str(base),
            "--bulk",
            str(bulk_path),
            "--chemical-potential",
            "Cu=-4.0",
            "--chemical-potential",
            "Au=-5.0",
        ]
    )
    assert code == 0


def test_write_results_csv(tmp_path):
    rows = [
        {
            "path": "a",
            "status": "ok",
            "formula": "Cu2",
            "surface_energy_ev_a2": 0.1,
            "surface_energy_mj_m2": 1602.0,
        }
    ]
    path = write_results_csv(rows, tmp_path / "out" / "results.csv")
    assert path.is_file()
    text = path.read_text()
    assert "surface_energy_ev_a2" in text
    assert "a,ok,Cu2" in text


def test_plot_surface_energies(tmp_path):
    try:
        import matplotlib  # noqa: F401
    except Exception as exc:
        pytest.skip(f"matplotlib unavailable: {exc}")
    from facet.energy import plot_surface_energies

    rows = [
        {
            "path": "a",
            "status": "ok",
            "surface_energy_ev_a2": 0.1,
            "surface_energy_mj_m2": 1602.0,
        },
        {
            "path": "b",
            "status": "ok",
            "surface_energy_ev_a2": 0.2,
            "surface_energy_mj_m2": 3204.0,
        },
    ]
    target = plot_surface_energies(rows, tmp_path / "energy.svg")
    assert target.is_file()
    assert target.stat().st_size > 0


def test_read_outcar_diagnostics_statuses(tmp_path):
    from facet.energy import read_outcar_diagnostics

    incomplete = tmp_path / "incomplete"
    incomplete.write_text(_outcar(-7.0))
    diag = read_outcar_diagnostics(incomplete)
    assert diag["status"] == "incomplete"
    assert diag["converged"] is None
    assert diag["energy_ev"] == pytest.approx(-7.0)

    static = tmp_path / "static"
    static.write_text(
        "  free  energy   TOTEN  =      -7.0 eV\n"
        "aborting loop because EDIFF is reached\n"
        "General timing and accounting informations for this job:\n"
    )
    diag = read_outcar_diagnostics(static)
    assert diag["status"] == "converged"
    assert diag["converged"] is True

    relaxed = tmp_path / "relaxed"
    relaxed.write_text(
        _outcar(-7.0)
        + "reached required accuracy - stopping structural energy minimisation\n"
        + "General timing and accounting informations for this job:\n"
    )
    diag = read_outcar_diagnostics(relaxed)
    assert diag["status"] == "converged"
    assert diag["ionic_converged"] is True

    unconverged = tmp_path / "unconverged"
    unconverged.write_text(
        _outcar(-7.0)
        + "General timing and accounting informations for this job:\n"
    )
    diag = read_outcar_diagnostics(unconverged)
    assert diag["status"] == "unconverged_ionic"
    assert diag["converged"] is False

    fatal = tmp_path / "fatal"
    fatal.write_text(_outcar(-7.0) + "VERY BAD NEWS!\n")
    diag = read_outcar_diagnostics(fatal)
    assert diag["status"] == "fatal_error"
    assert diag["converged"] is False


def test_require_converged_rejects_unverified_and_cli_flag(tmp_path):
    from facet.energy import read_outcar_diagnostics

    base = tmp_path / "calculations"
    _write_calc(base, "run", _slab(), -7.0)
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")

    strict_rows = analyze_slab_directories(
        base, bulk_path, bulk_energy=-16.0, require_converged=True
    )
    assert strict_rows[0]["status"] == "error"
    assert "not confirmed converged" in strict_rows[0]["error"]
    assert read_outcar_diagnostics(base / "run" / "OUTCAR")["status"] == "incomplete"

    assert (
        main(
            [
                str(base),
                "--bulk",
                str(bulk_path),
                "--bulk-energy",
                "-16",
                "--require-converged",
            ]
        )
        == 1
    )


def test_require_converged_accepts_finished_static_outcar(tmp_path):
    base = tmp_path / "calculations"
    directory = base / "static"
    directory.mkdir(parents=True)
    write(str(directory / "CONTCAR"), _slab(), format="vasp")
    (directory / "OUTCAR").write_text(
        "  free  energy   TOTEN  =      -7.0 eV\n"
        "aborting loop because EDIFF is reached\n"
        "General timing and accounting informations for this job:\n"
    )
    bulk_path = tmp_path / "bulk.vasp"
    write(str(bulk_path), _bulk(), format="vasp")
    rows = analyze_slab_directories(
        base, bulk_path, bulk_energy=-16.0, require_converged=True
    )
    assert rows[0]["status"] == "ok"
    assert rows[0]["outcar_status"] == "converged"
    assert rows[0]["outcar_converged"] is True
