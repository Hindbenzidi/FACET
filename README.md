# FACET

**Crystallographic Surface Generation Toolkit**

[![CI](https://github.com/Hindbenzidi/FACET/actions/workflows/ci.yml/badge.svg)](https://github.com/Hindbenzidi/FACET/actions/workflows/ci.yml)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

FACET generates VASP-ready slabs with real atomic-layer slicing, selective
dynamics, geometry validation, and reproducible metadata. It is a tested Python
package (`facet`) plus thin compatibility wrappers for the original scripts.

![FACET workflow](docs/assets/workflow.svg)

## At a glance

| Task | Command |
|---|---|
| Generate a slab | `facet POSCAR --hkl 2 1 1 --layers 6 -o slabs` |
| Generate all presets | `facet POSCAR --all -o slabs` |
| Symmetry-unique HKLs | `facet POSCAR --all --unique-hkls` |
| Target a slab thickness | `facet POSCAR --hkl 1 1 0 --thickness 12 -o slabs` |
| Generate terminations | `facet POSCAR --hkl 1 1 0 --terminations` |
| Validate a slab | `facet-validate slabs/110/POSCAR` |
| Analyze VASP energies | `facet-energy ./calculations --bulk POSCAR --bulk-outcar OUTCAR` |

## Features

- Miller-index parsing for compact (`211`, `-111`, `1-11`), spaced, mixed, and
  family (`{110}`) selections, including multi-digit and negative indices.
- Exact real atomic-layer slicing with lateral supercells and total vacuum
  control, plus optional minimum slab thickness in Å.
- VASP `Selective dynamics`: top N layers free, deeper layers fixed.
- Optional termination candidates, stoichiometry filtering, and chemical
  top/bottom layer-symmetry filtering.
- Optional symmetry-aware HKL reduction and slab space-group reporting through
  `spglib` (`facet[symmetry]`).
- Geometry/consistency validation: finite cell, degenerate-cell checks, minimum
  interatomic distance, vacuum, layer sequence, formal-charge polarity screen,
  and space group when available.
- Staged, atomic output replacement, overwrite protection, and dry runs.
- JSON/CSV metadata with ASE version, input SHA-256, layer table, cell,
  validation report, and configuration.
- VASP surface-energy analysis with stoichiometric bulk references or explicit
  chemical potentials, plus conservative OUTCAR convergence diagnostics.
- Optional MCP server with dry-run defaults, configurable write/read roots, and
  no shell or VASP execution.
- Hardened `slab_run.sh` that checks targets before copying templates and
  **never creates or copies `POTCAR`**.

## Requirements and installation

Core requirements:

- Python >= 3.9
- [ASE](https://wiki.fysik.dtu.dk/ase/) >= 3.22
- NumPy >= 1.21

Optional extras:

- `analysis`: `matplotlib` for surface-energy plots
- `symmetry`: `spglib` for unique HKL reduction and space-group summaries
- `mcp`: MCP server (Python >= 3.10; MCP 1.x or 2.x)

```bash
# Core package
python -m pip install -e .

# Optional extras
python -m pip install -e ".[analysis,symmetry,mcp]"

# Development environment
python -m pip install -e ".[analysis,symmetry,mcp,test]"
```

Without installing, run from the repository root with `python -m facet` or the
compatibility scripts such as `python surface_hkl_selector.py`.

## Quick start

```bash
# Interactive selection from POSCAR in the current directory
facet

# One surface, non-interactive
facet POSCAR --hkl 2 1 1 --layers 6 --vacuum 15 -o slabs

# Mixed selection with a negative index and a family
facet POSCAR --hkls "-1 1 0,{110}" --layers 4 -o slabs

# All seven presets
facet POSCAR --all --layers 4 -o ase_surfaces_hkl1

# Symmetry-inequivalent surfaces (requires the symmetry extra)
facet POSCAR --all --unique-hkls -o unique_slabs

# Grow the slab until its atomic thickness reaches at least 12 Å
facet POSCAR --hkl 1 1 0 --layers 2 --thickness 12 -o thick_slabs

# Termination candidates with stoichiometry and chemical-symmetry filters
facet POSCAR --hkl 0 0 1 --terminations --stoichiometric --chemical-symmetric -o terms

# Preview without writing anything
facet POSCAR --hkl 1 1 1 --dry-run
```

A generated Cu(110) slab can be previewed directly from the POSCAR output:

![FACET-generated Cu(110) slab](docs/assets/cu110-slab.svg)

### HKL syntax

| Input | Parsed as |
|---|---|
| `211` | `(2, 1, 1)` |
| `-111` | `(-1, 1, 1)` |
| `1-11` | `(1, -1, 1)` |
| `2,1,1` or `2 1 1` | `(2, 1, 1)` — a complete three-integer input is one HKL |
| `-1 1 1` | `(-1, 1, 1)` |
| `(-2 1 1)` | `(-2, 1, 1)` inside a combined selection |
| `{111}` | all signed permutations: 8 channels |
| `{211}` | all signed permutations: 24 channels |
| `{110}` | all signed permutations: 12 channels |
| `1,3,211,{110}` | interactive menu picks 1 and 3, HKL 211, and the {110} family |

In interactive mode, single digits `1`–`7` select menu entries. A complete
three-integer input such as `2,1,1` is always interpreted as one Miller index,
not as menu picks. `{hkl}` enumerates signed permutations of the magnitudes; it
does not reduce by the bulk space group. Use `--unique-hkls` for spglib-based
reduction. The seven presets are `001`, `010`, `011`, `100`, `101`, `110`, and
`111`; arbitrary non-zero integer HKLs are accepted.

## Slab generation details

### Options

| Option | Default | Description |
|---|---|---|
| `input_path` | `POSCAR` | Input structure (POSCAR, CONTCAR, CIF, etc.) |
| `-o`, `--output-dir` | `ase_surfaces_hkl1` | Dedicated output directory |
| `--layers` | `4` | Minimum/exact number of real atomic layers |
| `--thickness` | off | Minimum atomic slab thickness in Å; grows `--layers` as needed |
| `--vacuum` | `15.0` Å | Total vacuum thickness |
| `--supercell-a`, `--supercell-b` | `1` | Lateral repeats along surface vectors |
| `--relax-top-layers` | `2` | Top N layers allowed to move |
| `--layer-tolerance` | `0.35` Å | Max z gap inside one atomic layer |
| `--max-ase-repeats` | `8` | Max temporary ASE repeats used while cutting |
| `--terminations` | off | Generate unique atomic-layer termination candidates |
| `--unique-hkls` | off | Reduce requested HKLs using the bulk space group (`spglib`) |
| `--stoichiometric` | off | Keep slabs matching bulk element fractions |
| `--stoichiometry-tolerance` | `1e-6` | Element-fraction tolerance for `--stoichiometric` |
| `--chemical-symmetric` | off | Keep slabs whose layer-formula sequence is palindromic |
| `--min-distance` | `0.5` Å | Minimum allowed interatomic distance for validation |
| `--min-vacuum` | `5.0` Å | Vacuum threshold reported in validation |
| `--oxidation-state EL=VAL` | — | Formal oxidation state for polarity screening (repeatable) |
| `--write-cif` | off | Also write `slab.cif` |
| `--hkl H K L` | — | Non-interactive single HKL |
| `--hkls SPEC` | — | Non-interactive mixed HKL/family specification |
| `--all` | off | Seven preset surfaces, no prompt |
| `--force` | off | Replace an existing non-empty output directory |
| `--dry-run` | off | Validate and build in memory without writing files |
| `--version` | — | Print version |

`--thickness` is a minimum target: `--layers` remains the lower bound. If the
requested thickness cannot be reached within `--max-ase-repeats`, generation
reports a failure instead of silently writing a thinner slab. For
`--terminations`, each candidate window is grown until it meets the target when
possible; candidates that cannot reach it are skipped.

### Output layout

```text
ase_surfaces_hkl1/
├── 111/
│   ├── POSCAR
│   └── summary.json
├── 211/
│   ├── POSCAR
│   └── summary.json
├── m111/                  # (-1, 1, 1)
├── h10_k0_l1/             # explicit label when an index has 10+ digits
├── surface_summary.csv
└── run_manifest.json
```

With `--terminations --layers 2`, candidates are written as
`<hkl>/term_01/POSCAR`, `<hkl>/term_02/POSCAR`, and so on. Labels preserve the
compact spelling for single-digit indices (`211`, `m111`) and switch to explicit
`h{h}_k{k}_l{l}` labels when any index has more than one digit, avoiding
collisions such as `(1,0,0)` versus `(10,0,0)`.

Output is staged in a temporary sibling directory and moved into place only
after generation completes. Existing output is left untouched unless `--force`
is given; `--force` uses a temporary backup. The current working directory and
filesystem root are rejected as output directories.

Each `summary.json` contains the requested configuration, the actual
`layers_used`, the selective-dynamics table, input path/SHA-256, and a
`geometry` validation report. `surface_summary.csv` includes a compact subset
for spreadsheet-style triage.

### Geometry validation and scientific notes

Every generated slab is validated before its files are retained. The
`geometry` report in `summary.json` contains:

- `formula`, `natoms`, `surface_area_angstrom2`, `cell_height_angstrom`,
  `atomic_thickness_angstrom`, and `vacuum_thickness_angstrom`;
- `minimum_interatomic_distance_angstrom` and the configured threshold/cutoff;
- `layer_sequence_bottom_to_top` and `chemical_top_bottom_symmetric`;
- `polarity`: `assessed` with `polar`/`nonpolar` when every element has a formal
  oxidation state, otherwise `unavailable` with the missing elements;
- `symmetry`: spglib space-group metadata when `spglib` is installed, otherwise
  an explicit unavailable reason;
- `checks`: `finite_geometry`, `nondegenerate_cell`, `minimum_distance`,
  `vacuum`, and `geometry`; `ok` combines geometry and vacuum checks.

Geometry checks that fail finite/nondegenerate/overlap criteria cause that
surface to be reported as a failure rather than written. Vacuum and formal
polarity are reported separately because acceptable vacuum depends on the
calculation, and formal charges are a screening assumption rather than a
first-principles result.

Important limitations:

- `--chemical-symmetric` checks only the bottom-to-top **layer-formula
  sequence**. It does not assert geometric space-group symmetry of the slab.
- Polarity classification requires user-supplied formal oxidation states. It is
  a charge-neutrality screen, not a prediction of surface reconstruction or
  electronic polarity.
- `--terminations` deduplicates candidates by the per-layer chemical formula
  stack only. It is a simple candidate enumerator, not a symmetry-reduced,
  stoichiometry-guaranteed, or cyclic-termination finder; inspect generated
  candidates before calculations.
- The layer detector groups atoms by z gap (`--layer-tolerance`). Very small or
  large tolerances can merge or split layers; inspect the reported layer table
  for unusual or triclinic structures.
- `--unique-hkls` uses the full space-group point group, which can identify
  opposite normals and sign-related indices for centrosymmetric crystals. For
  polar or non-centrosymmetric crystals, choose termination and sign explicitly
  when they matter.
- The generator never creates, reads, modifies, or copies `POTCAR` files.

### Standalone slab validation

```bash
facet-validate slabs/110/POSCAR
facet-validate slabs/110/POSCAR --json --oxidation-state Ti=4 --oxidation-state O=-2
```

`facet-validate` exits non-zero when geometry or vacuum checks fail. It reads
structures through the same ASE path as the generator and reports missing
`spglib` as unavailable symmetry rather than failing geometry validation.

## Surface-energy analysis

Use the rewritten analysis module or its compatibility wrapper:

```bash
facet-energy ./calculations \
  --bulk bulk/POSCAR \
  --bulk-outcar bulk/OUTCAR \
  --csv results.csv \
  --json results.json

# Optional plot (requires matplotlib extra)
facet-energy ./calculations \
  --bulk bulk/POSCAR \
  --bulk-energy -123.456 \
  --plot surface_energies.svg

# Non-stoichiometric slabs using chemical potentials in eV
facet-energy ./calculations \
  --bulk bulk/POSCAR \
  --chemical-potential Cu=-4.0 \
  --chemical-potential Au=-5.0

# Strict mode: only analyze OUTCAR files with confirmed convergence markers
facet-energy ./calculations --bulk bulk/POSCAR --bulk-energy -123.456 --require-converged
```

Equivalent source command: `python Esurf.py ...`.

The analyzer recursively finds directories containing `OUTCAR`, requires a
`CONTCAR` in each, and reads the final `free energy TOTEN` value. It reports both
eV/Å² and mJ/m² (`1 eV/Å² = 16021.76634 mJ/m²`) and writes CSV/JSON with
per-calculation status and errors.

For a stoichiometric slab, supply `--bulk` and either `--bulk-energy` or
`--bulk-outcar`:

```text
γ = [E_slab - N_slab * (E_bulk / N_bulk)] / (2 A)
```

For a non-stoichiometric slab, supply `--chemical-potential ELEMENT=EV` for
every element in the slab:

```text
γ = [E_slab - Σ_i N_i μ_i] / (2 A)
```

`--n-surfaces` defaults to 2 (two equivalent slab surfaces). The area is taken
from the CONTCAR cell vectors `a` and `b`; ensure the cell matches the surface
you intend to analyze.

### OUTCAR convergence diagnostics

Analysis rows and JSON include `outcar_status`, `outcar_converged`,
`outcar_finished`, `ionic_converged`, `electronic_converged`, and `fatal_error`.
The status values are intentionally conservative:

| Status | Meaning |
|---|---|
| `converged` | Clean VASP footer plus convergence evidence appropriate to the run |
| `unverified` | Footer present but convergence evidence is insufficient |
| `incomplete` | No clean timing/accounting footer; `converged` is `null` |
| `unconverged_ionic` | Multiple TOTEN records without VASP's ionic convergence message |
| `fatal_error` | Recognized VASP fatal marker; `converged` is `false` |

By default the final `TOTEN` is still reported so existing workflows keep
working. `--require-converged` (and `require_converged=True` in the Python/MCP
API) turns any `converged is not True` result into an error row instead of
silently treating an incomplete run as production data.

## VASP directory runner

`slab_run.sh` prepares each generated slab directory and can run a calculation:

```bash
# Preview actions without modifying files or running anything
./slab_run.sh --dry-run ase_surfaces_hkl1 bash run.sh

# Preflight all targets for POTCAR, copy INCAR/KPOINTS/run.sh, then run
./slab_run.sh ase_surfaces_hkl1 bash run.sh
```

The script is strict (`set -euo pipefail`), passes the command as an argument
array rather than evaluating a shell string, and **never creates or copies
`POTCAR`**. Before copying templates or launching anything, it verifies that
every target slab directory already has a user-provided `POTCAR`; if any is
missing, it exits without partial modifications.

## Python API

```python
from facet.core import GenerateConfig, generate_slabs, read_bulk
from facet.validation import slab_geometry_report

bulk = read_bulk("POSCAR")
config = GenerateConfig(
    layers=4,
    vacuum=15.0,
    relax_top_layers=2,
    oxidation_states={"Ti": 4, "O": -2},
)
result = generate_slabs(
    bulk,
    hkls=[(1, 1, 1)],
    output_dir="slabs",
    config=config,
)
print(result.manifest)

slab = read_bulk("slabs/111/POSCAR")
report = slab_geometry_report(slab)
print(report["checks"], report["layer_sequence_bottom_to_top"])
```

`generate_slabs` raises typed errors (`ConfigError`, `InputStructureError`,
`OutputExistsError`) for invalid inputs and returns a `GenerationResult` with
records, failures, manifest, and commit status. Individual surface failures
are collected in `result.failures` instead of aborting other requested HKLs.

## Optional MCP server

Install the extra and launch over stdio:

```bash
python -m pip install -e ".[mcp]"
facet-mcp
```

Tools:

- `list_surfaces()`
- `inspect_structure(path)`
- `generate_slabs(input_path, hkls=..., ...)` — supports thickness, filters,
  oxidation states, and `unique_hkls`
- `validate_slab(path, ...)`
- `read_run_summary(output_dir)`
- `calculate_surface_energy(slab_path, slab_outcar, bulk_path, ...)`

Safety defaults:

- `generate_slabs` defaults to `dry_run=True`; pass `dry_run=False` to write.
- Writes are restricted to the server's current working directory by default.
  Set `FACET_MCP_OUTPUT_ROOTS` to an `os.pathsep`-separated list of allowed
  write roots.
- Reads are allowed across the local filesystem by default for compatibility.
  Set `FACET_MCP_READ_ROOTS` to an `os.pathsep`-separated list of allowed read
  roots to enforce an input sandbox as well.
- The MCP server never executes shell commands, Slurm jobs, or VASP, and never
  creates or copies `POTCAR`.
- Energy tools can require confirmed OUTCAR convergence with
  `require_converged=True`.

## Compatibility wrappers

- `surface_hkl_selector.py` — preferred original entry point; delegates to
  `facet.cli.main`.
- `surface_hkl_generator.py` — legacy wrapper; defaults to all seven presets
  when no mode is supplied.
- `build_surf.py` — legacy wrapper around the same unified generator.
- `Esurf.py` — compatibility wrapper for `facet.energy.main`.

## Interoperability

All outputs are plain formats: VASP `POSCAR`/`CONTCAR`, optional CIF, JSON
manifests/summaries, and CSV tables. Downstream ASE or VASP workflows can
consume them directly without a FACET-specific dependency; no external tool is
required to read the output.

## Development

```bash
python -m pip install -e ".[analysis,symmetry,mcp,test]"
python -m pytest
ruff check .
```

Tests cover HKL parsing, symmetry-aware HKL reduction, thickness and filter
behavior, geometry/polarity validation, collision-free labels, config/input
validation, atomic staged output, overwrite protection, dry runs, termination
output, CLI behavior, OUTCAR convergence diagnostics, shell-runner preflight,
and surface-energy calculations.

## Citation and license

MIT License; see `LICENSE`. Citation metadata is in `CITATION.cff`.
