# Changelog

## Unreleased

- Renamed the project to FACET (Crystallographic Surface Generation Toolkit).

## 0.2.0

- Consolidated slab-building logic into the `facet` package and CLI.
- Fixed interactive parsing of positive triplets such as `2,1,1`.
- Added collision-free labels for multi-digit Miller indices.
- Added strict input/config validation, dry runs, overwrite protection, and
  atomic staged output commits.
- Added reproducibility metadata and deterministic output summaries.
- Rewrote surface-energy analysis with ASE structure parsing, explicit
  stoichiometry/chemical-potential handling, CSV/JSON output, and optional
  matplotlib plotting.
- Hardened `slab_run.sh` and removed automatic `POTCAR` copying.
- Added optional MCP server with dry-run default and allowed output roots.
- Added packaging metadata, tests, CI, license, and citation metadata.
