import pytest

from facet.wulff import WulffResult, wulff_cluster


def test_wulff_cluster_fcc_copper():
    result = wulff_cluster(
        "Cu",
        [(1, 1, 1), (1, 0, 0), (1, 1, 0)],
        [1.00, 1.05, 1.15],
        size=200,
        structure="fcc",
        latticeconstant=3.615,
    )
    assert isinstance(result, WulffResult)
    assert result.symbol == "Cu"
    assert result.structure == "fcc"
    assert result.surfaces == [(1, 1, 1), (1, 0, 0), (1, 1, 0)]
    assert result.energies == [1.0, 1.05, 1.15]
    assert result.size_requested == 200
    assert result.size_actual > 0
    assert result.atoms.get_chemical_symbols() == ["Cu"] * len(result.atoms)


def test_wulff_cluster_validation():
    with pytest.raises(ValueError, match="non-empty chemical symbol"):
        wulff_cluster("", [(1, 0, 0)], [1.0])
    with pytest.raises(ValueError, match="Duplicate surface"):
        wulff_cluster("Cu", [(1, 0, 0), (1, 0, 0)], [1.0, 1.1])
    with pytest.raises(ValueError, match="Expected 2 energies"):
        wulff_cluster("Cu", [(1, 0, 0), (1, 1, 1)], [1.0])
    with pytest.raises(ValueError, match="finite and > 0"):
        wulff_cluster("Cu", [(1, 0, 0)], [0])
    with pytest.raises(ValueError, match="Unsupported structure"):
        wulff_cluster("Cu", [(1, 0, 0)], [1.0], structure="diamond")
    with pytest.raises(ValueError, match="Unsupported rounding"):
        wulff_cluster("Cu", [(1, 0, 0)], [1.0], rounding="nearest")
    with pytest.raises(ValueError, match="size"):
        wulff_cluster("Cu", [(1, 0, 0)], [1.0], size=0)
    with pytest.raises(ValueError, match="latticeconstant"):
        wulff_cluster("Cu", [(1, 0, 0)], [1.0], latticeconstant=-1)
