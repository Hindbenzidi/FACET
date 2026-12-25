#!/usr/bin/env python3
"""Compatibility entry point for the original slab-selector script."""

from slabgen.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
