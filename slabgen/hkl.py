#!/usr/bin/env python3
"""Miller-index parsing, family expansion, and filesystem-safe labels."""

from __future__ import annotations

import re
from itertools import permutations
from typing import Iterable, List, Sequence, Set, Tuple

HKL = Tuple[int, int, int]

PRESET_HKLS: Tuple[HKL, ...] = (
    (0, 0, 1),
    (0, 1, 0),
    (0, 1, 1),
    (1, 0, 0),
    (1, 0, 1),
    (1, 1, 0),
    (1, 1, 1),
)

# Backward-compatible name used by the original scripts.
HKLS_UP_TO_1: List[HKL] = list(PRESET_HKLS)

_INT_RE = re.compile(r"[+-]?\d+\Z")
_COMPACT_HKL_RE = re.compile(r"(-?\d)(-?\d)(-?\d)\Z")


def validate_hkl(hkl: Sequence[int]) -> HKL:
    """Return a validated integer HKL triplet."""
    if len(hkl) != 3:
        raise ValueError(f"Expected three Miller indices, got {len(hkl)}")
    try:
        values = tuple(int(value) for value in hkl)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Miller indices must be integers: {hkl!r}") from exc
    if values == (0, 0, 0):
        raise ValueError("Miller indices cannot be all zero (0,0,0)")
    return values  # type: ignore[return-value]


def parse_hkl_token(token: str) -> HKL:
    """Parse one HKL token.

    Accepted forms:
      * three integers separated by spaces or commas: ``-1 1 1``, ``2,1,1``
      * compact single-digit indices: ``211``, ``-111``, ``1-11``
    """
    text = token.strip()
    if not text:
        raise ValueError("Empty Miller index")

    parts = [part for part in re.split(r"\s*,\s*|\s+", text) if part]
    if len(parts) == 3:
        try:
            return validate_hkl([int(part) for part in parts])
        except ValueError as exc:
            raise ValueError(f"Invalid Miller index token: {token!r}") from exc

    match = _COMPACT_HKL_RE.fullmatch(text)
    if match:
        return validate_hkl(match.groups())

    raise ValueError(
        f"Cannot parse Miller index token {token!r}; use e.g. 211, -111, "
        "1-11, or '2 1 1'"
    )


def hkl_family(hkl: Sequence[int]) -> List[HKL]:
    """Return signed permutations of a Miller index: the crystallographic {hkl} set.

    This enumerates every permutation of the magnitudes and every sign
    combination on non-zero components. It does not symmetry-reduce the result
    using the bulk space group.
    """
    seed = validate_hkl(hkl)
    members: Set[HKL] = set()
    for perm in permutations((abs(seed[0]), abs(seed[1]), abs(seed[2]))):
        signs = [[-1, 1] if value != 0 else [1] for value in perm]
        for s0 in signs[0]:
            for s1 in signs[1]:
                for s2 in signs[2]:
                    members.add((s0 * perm[0], s1 * perm[1], s2 * perm[2]))
    return sorted(members)


def format_hkl(hkl: Sequence[int]) -> str:
    """Human-readable Miller index label, e.g. ``(2, 1, 1)``."""
    h, k, ell = validate_hkl(hkl)
    return f"({h}, {k}, {ell})"


def hkl_label(hkl: Sequence[int]) -> str:
    """Return a collision-free, filesystem-safe label for an HKL.

    Single-digit indices keep the original compact spelling (``211``,
    ``m111``). Indices containing a value of 10 or more use an explicit
    ``h{h}_k{k}_l{l}`` form so that (1,0,0) and (10,0,0) cannot collide.
    """
    h, k, ell = validate_hkl(hkl)
    values = (h, k, ell)
    if all(abs(value) <= 9 for value in values):
        return "".join(
            f"m{abs(value)}" if value < 0 else str(value) for value in values
        )
    return f"h{h}_k{k}_l{ell}"


# Backward-compatible name; the implementation is now collision-safe.
def compact_hkl(hkl: Sequence[int]) -> str:
    return hkl_label(hkl)


def _is_int_token(token: str) -> bool:
    return _INT_RE.fullmatch(token) is not None


def _tokenize_selection(raw: str) -> List[str]:
    """Tokenize interactive/CLI selection while preserving braces and parens."""
    text = raw.strip()
    if not text:
        return []

    residual = re.sub(r"\{[^{}]*\}|\([^()]*\)", " ", text)
    if any(char in residual for char in "{}()"):
        raise ValueError("Unbalanced braces or parentheses in HKL selection")

    return re.findall(r"\{[^{}]*\}|\([^()]*\)|[^\s,{}()]+", text)


def parse_hkl_selection(raw: str, *, allow_menu: bool = False) -> List[HKL]:
    """Parse a comma/space-separated selection of HKLs and families.

    ``{hkl}`` expands to all signed permutations. A full input of exactly
    three integer tokens, e.g. ``2,1,1`` or ``-1 1 1``, is treated as one HKL.
    Parenthesized triplets, e.g. ``(-2 1 1)``, are accepted inside combined
    selections. With ``allow_menu=True`` single digits 1-7 select the preset
    menu entries unless the whole input is exactly three integer tokens.
    """
    text = raw.strip()
    if not text:
        raise ValueError("No HKL selection provided")

    if allow_menu and text.lower() in {"a", "all"}:
        return list(PRESET_HKLS)

    tokens = _tokenize_selection(text)
    if not tokens:
        raise ValueError("No HKL selection provided")

    # A complete three-integer selection is always one HKL. This prevents
    # "2,1,1" from being misread as preset menu picks 2 and 1.
    if len(tokens) == 3 and all(_is_int_token(token) for token in tokens):
        return [parse_hkl_token(" ".join(tokens))]

    selected: List[HKL] = []
    index = 0
    while index < len(tokens):
        token = tokens[index]

        if token.startswith("{"):
            inner = token[1:-1].strip()
            if not inner:
                raise ValueError("Empty family token '{}'")
            for member in hkl_family(parse_hkl_token(inner)):
                if member not in selected:
                    selected.append(member)
            index += 1
            continue

        if token.startswith("("):
            inner = token[1:-1].strip()
            if not inner:
                raise ValueError("Empty parenthesized Miller index '()'")
            hkl = parse_hkl_token(inner)
            if hkl not in selected:
                selected.append(hkl)
            index += 1
            continue

        if _is_int_token(token):
            if (
                allow_menu
                and len(token) == 1
                and token.isdigit()
                and 1 <= int(token) <= len(PRESET_HKLS)
            ):
                hkl = PRESET_HKLS[int(token) - 1]
                if hkl not in selected:
                    selected.append(hkl)
                index += 1
                continue

            # Negative or multi-digit triplets may appear as separate tokens.
            if (
                index + 2 < len(tokens)
                and all(_is_int_token(value) for value in tokens[index : index + 3])
            ):
                hkl = parse_hkl_token(" ".join(tokens[index : index + 3]))
                if hkl not in selected:
                    selected.append(hkl)
                index += 3
                continue

        try:
            hkl = parse_hkl_token(token)
        except ValueError as exc:
            if allow_menu:
                raise ValueError(
                    f"Cannot parse '{token}'; use menu numbers 1-7, compact HKLs "
                    "like 211/-111/1-11, parenthesized triplets, or {hkl} families"
                ) from exc
            raise ValueError(f"Cannot parse HKL selection token '{token}'") from exc

        if hkl not in selected:
            selected.append(hkl)
        index += 1

    if not selected:
        raise ValueError("No HKL selection provided")
    return selected


def parse_hkls(values: Iterable[Sequence[int]]) -> List[HKL]:
    """Validate and deduplicate an iterable of HKL triplets."""
    result: List[HKL] = []
    for value in values:
        hkl = validate_hkl(value)
        if hkl not in result:
            result.append(hkl)
    return result
