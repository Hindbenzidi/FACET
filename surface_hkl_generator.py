#!/usr/bin/env python3
"""Compatibility wrapper for the older generator script.

The original script generated all seven preset surfaces without prompting.
That remains the default here; pass --hkl/--hkls/--all or --help to use the
new CLI explicitly.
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
