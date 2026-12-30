# Changelog

## Unreleased

- Added `facet.wulff.wulff_cluster()` to build finite Wulff clusters from
  user-supplied surface energies via ASE's Wulff construction.
- Added a reproducible README figure generator with Miller-index, slab-anatomy,
  surface-termination, and Wulff-morphology illustrations generated from FACET
  and ASE structures.

## 0.3.0

- Renamed the project to FACET (Crystallographic Surface Generation Toolkit).
- Added per-slab geometry/vacuum/minimum-distance validation reports, layer
  symmetry classification, optional formal-charge polarity screening, and the
  standalone `facet-validate` command.
- Added symmetry-aware HKL reduction and space-group summaries via the optional
  `symmetry` (`spglib`) extra.
- Added `--thickness` minimum-thickness growth, `--stoichiometric`, and
  `--chemical-symmetric` termination/slab filters.
- Added conservative OUTCAR convergence diagnostics and `--require-converged`
  for surface-energy analysis and MCP energy calculations.
- Extended the MCP server with `validate_slab`, thickness/filter/oxidation
  options, unique HKLs, convergence checks, and optional
  `FACET_MCP_READ_ROOTS` sandboxing.
- Added atomic-structure and workflow artwork to the README and expanded
  scientific-method, limitation, and interoperability documentation.
- Hardened `slab_run.sh` to preflight every target for a user-provided POTCAR
  before copying templates or launching any command; added shell tests.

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
