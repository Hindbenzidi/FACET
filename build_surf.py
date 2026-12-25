#!/usr/bin/env python3
"""Compatibility wrapper for the old ``build_surf.py`` script.

The old fixed surface list is replaced by the unified generator, which keeps
the same preset surfaces (001 through 111) and now writes the standard output
layout. Prefer ``surface_hkl_selector.py`` or the ``slabgen`` command.
"""

from __future__ import annotations

import sys
from typing import List

from slabgen.cli import main

_MODE_FLAGS = {"--hkl", "--hkls", "--all", "-h", "--help", "--version"}


def _legacy_argv(argv: List[str]) -> List[str]:
    if any(argument in _MODE_FLAGS for argument in argv):
        return argv
    return ["--all", *argv]


if __name__ == "__main__":
    raise SystemExit(main(_legacy_argv(sys.argv[1:])))
