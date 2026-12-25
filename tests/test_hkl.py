import pytest

from slabgen.hkl import (
    PRESET_HKLS,
    format_hkl,
    hkl_family,
    hkl_label,
    parse_hkl_selection,
    parse_hkl_token,
    validate_hkl,
)


@pytest.mark.parametrize(
    "token,expected",
    [
        ("211", (2, 1, 1)),
        ("-111", (-1, 1, 1)),
        ("1-11", (1, -1, 1)),
        ("-1-1-1", (-1, -1, -1)),
        ("2,1,1", (2, 1, 1)),
        ("-1 1 1", (-1, 1, 1)),
        ("10, 0, 0", (10, 0, 0)),
    ],
)
def test_parse_hkl_token(token, expected):
    assert parse_hkl_token(token) == expected


@pytest.mark.parametrize("token", ["", "0,0,0", "000", "1 2", "abc", "1-2"])
def test_parse_hkl_token_rejects_invalid(token):
    with pytest.raises(ValueError):
        parse_hkl_token(token)


def test_validate_hkl_rejects_zero():
    with pytest.raises(ValueError):
        validate_hkl((0, 0, 0))


def test_family_counts_and_membership():
    assert len(hkl_family((1, 1, 1))) == 8
    assert len(hkl_family((2, 1, 1))) == 24
    assert len(hkl_family((1, 1, 0))) == 12
    assert (0, 0, -1) in hkl_family((1, 0, 0))
    assert len(set(hkl_family((3, 2, 1)))) == 48


def test_labels_are_collision_free_for_multi_digit_indices():
    labels = {
        hkl_label((1, 0, 0)),
        hkl_label((10, 0, 0)),
        hkl_label((1, 1, 1)),
        hkl_label((11, 1, 1)),
        hkl_label((-1, 1, 1)),
        hkl_label((1, -1, 1)),
        hkl_label((-10, 1, 1)),
    }
    assert len(labels) == 7
    assert hkl_label((1, 0, 0)) == "100"
    assert hkl_label((10, 0, 0)) == "h10_k0_l0"
    assert hkl_label((-1, 1, 1)) == "m111"
    assert hkl_label((1, -1, 1)) == "1m11"
    assert format_hkl((2, -1, 1)) == "(2, -1, 1)"


def test_interactive_parser_does_not_split_positive_triplet_into_menu_picks():
    assert parse_hkl_selection("2,1,1", allow_menu=True) == [(2, 1, 1)]
    assert parse_hkl_selection("2 1 1", allow_menu=True) == [(2, 1, 1)]
    assert parse_hkl_selection("-1 1 1", allow_menu=True) == [(-1, 1, 1)]


def test_interactive_mixed_selection():
    selected = parse_hkl_selection("1,3,211,{110}", allow_menu=True)
    assert selected[0] == (0, 0, 1)
    assert selected[1] == (0, 1, 1)
    assert (2, 1, 1) in selected
    assert len(selected) == len(set(selected))
    assert len(selected) == 14


def test_parenthesized_triplet_in_combination():
    assert parse_hkl_selection("(-1 1 1),2", allow_menu=True) == [
        (-1, 1, 1),
        (0, 1, 0),
    ]


def test_parenthesized_triplet_non_interactive():
    assert parse_hkl_selection("(2 1 1),-111", allow_menu=False) == [
        (2, 1, 1),
        (-1, 1, 1),
    ]


def test_non_interactive_parser_groups_triplets_and_families():
    selected = parse_hkl_selection("-1 1 0,{100}", allow_menu=False)
    assert selected[0] == (-1, 1, 0)
    assert (1, 0, 0) in selected
    assert len(selected) == len(set(selected))
    assert len(selected) == 7


def test_all_presets_unique():
    assert len(PRESET_HKLS) == 7
    assert len(set(PRESET_HKLS)) == 7
    assert (0, 0, 0) not in PRESET_HKLS


def test_parser_rejects_unbalanced_or_empty_selection():
    with pytest.raises(ValueError):
        parse_hkl_selection("1,not-an-hkl", allow_menu=True)
    with pytest.raises(ValueError):
        parse_hkl_selection("{110", allow_menu=True)
    with pytest.raises(ValueError):
        parse_hkl_selection("", allow_menu=True)
