# material-science-slab-generator

ASE-based slab generation and surface-energy analysis for materials-science
workflows, with VASP-ready POSCAR output and selective dynamics.

The project provides one tested Python package, `slabgen`, plus thin
compatibility wrappers for the original scripts.

## Features

- Generate slabs for preset, custom, negative, multi-digit, and family Miller
  indices.
- Interactive selection or fully non-interactive CLI modes.
- Exact real atomic-layer slicing, lateral supercells, and total vacuum control.
- VASP selective dynamics: top N layers free, deeper layers fixed.
- Optional unique-termination candidate generation and CIF output.
- Staged, atomic output replacement with overwrite protection and dry runs.
- Reproducible JSON/CSV metadata with ASE version, input SHA-256, layer table,
  cell, and CLI configuration.
- VASP surface-energy analysis with stoichiometric bulk references or explicit
  chemical potentials.
- Safe shell runner that copies templates but never creates or copies `POTCAR`.
- Optional MCP server with dry-run defaults, allowed output roots, and no shell
  execution.

## Requirements

- Python >= 3.9
- [ASE](https://wiki.fysik.dtu.dk/ase/) >= 3.22
- NumPy >= 1.21

Optional:

- `matplotlib` for surface-energy plots (`pip install -e ".[analysis]"`)
- `mcp` (Python >= 3.10, MCP 1.x or 2.x) for the MCP server
  (`pip install -e ".[mcp]"`)

## Installation

```bash
# From this repository
python -m pip install -e .

# Optional extras
python -m pip install -e ".[analysis,mcp]"
```

Without installing, run from the repository root with `python -m slabgen` or
with the compatibility scripts such as `python surface_hkl_selector.py`.

## Slab generation

```bash
# Interactive selection from POSCAR in the current directory
slabgen

# One surface, non-interactive
slabgen POSCAR --hkl 2 1 1 --layers 6 --vacuum 15

# Mixed selection with a family: negative index and {110}
slabgen POSCAR --hkls "-1 1 0,{110}" --layers 4 -o slabs

# All seven presets
slabgen POSCAR --all --layers 4 -o ase_surfaces_hkl1

# Preview without writing anything
slabgen POSCAR --hkl 1 1 1 --dry-run

# Replace an existing non-empty output directory
slabgen POSCAR --hkl 1 1 1 -o slabs --force
```

From source, `python -m slabgen ...` and `python surface_hkl_selector.py ...`
provide the same interface.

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
| `a` | all seven interactive presets |

In interactive mode, single digits `1`–`7` select menu entries. A complete
three-integer input such as `2,1,1` is always interpreted as one Miller index,
not as menu picks. `{hkl}` enumerates signed permutations of the magnitudes; it
does not reduce by the bulk space group, so symmetry-equivalent surfaces may
appear separately.

The seven presets are `001`, `010`, `011`, `100`, `101`, `110`, and `111`.
Arbitrary non-zero integer HKLs are accepted by the parser and generator.

### Options

| Option | Default | Description |
|---|---|---|
| `input_path` | `POSCAR` | Input structure (POSCAR, CONTCAR, CIF, etc.) |
| `-o`, `--output-dir` | `ase_surfaces_hkl1` | Dedicated output directory |
| `--layers` | `4` | Exact number of real atomic layers to keep |
| `--vacuum` | `15.0` Å | Total vacuum thickness |
| `--supercell-a` | `1` | Repeat along surface `a` |
| `--supercell-b` | `1` | Repeat along surface `b` |
| `--relax-top-layers` | `2` | Top N layers allowed to move |
| `--layer-tolerance` | `0.35` Å | Max z gap inside one atomic layer |
| `--max-ase-repeats` | `8` | Max temporary ASE repeats used while cutting |
| `--terminations` | off | Generate unique atomic-layer termination candidates |
| `--write-cif` | off | Also write `slab.cif` |
| `--hkl H K L` | — | Non-interactive single HKL |
| `--hkls SPEC` | — | Non-interactive mixed HKL/family specification |
| `--all` | off | Seven preset surfaces, no prompt |
| `--force` | off | Replace an existing non-empty output directory |
| `--dry-run` | off | Validate and build in memory without writing |
| `--version` | — | Print version |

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

With `--terminations --layers 2`, candidate slabs are written as
`<hkl>/term_01/POSCAR`, `<hkl>/term_02/POSCAR`, and so on.

Labels preserve the compact spelling for single-digit indices (`211`, `m111`)
and switch to explicit `h{h}_k{k}_l{l}` labels when any index has more than one
digit, avoiding collisions such as `(1,0,0)` versus `(10,0,0)`. Paths stored in
`summary.json` and the CSV are relative to the output directory.

Output is built in a temporary sibling directory and moved into place only
when generation completes. If the destination exists and is non-empty,
generation refuses to touch it unless `--force` is provided; `--force` uses a
temporary backup. The current working directory and filesystem root are never
accepted as output directories.

### Selective dynamics and scientific notes

- `apply_top_layer_constraints` fixes layers below the top
  `--relax-top-layers` layers with ASE `FixAtoms`, written to POSCAR with
  `Selective dynamics` flags (`T T T` free, `F F F` fixed).
- `--relax-top-layers 0` fixes every layer. A value greater than or equal to
  `--layers` leaves all layers free and omits selective dynamics.
- `--vacuum` is the total vacuum thickness in Å (distributed on both sides of
  the slab by ASE centering).
- `--terminations` deduplicates candidates by the per-layer chemical formula
  stack only. It is a simple candidate enumerator, not a symmetry-reduced or
  stoichiometry-filtered termination finder; inspect generated candidates
  before running calculations.
- The layer detector groups atoms by z gap (`--layer-tolerance`). Very small or
  very large tolerances can merge or split atomic layers; verify the reported
  layer table for unusual or triclinic structures.
- The generator never creates, reads, modifies, or copies `POTCAR` files.

## Surface-energy analysis

Use the rewritten analysis module or its compatibility wrapper:

```bash
slabgen-energy ./calculations \
  --bulk bulk/POSCAR \
  --bulk-outcar bulk/OUTCAR \
  --csv results.csv \
  --json results.json

# Optional plot (requires matplotlib extra)
slabgen-energy ./calculations \
  --bulk bulk/POSCAR \
  --bulk-energy -123.456 \
  --plot surface_energies.svg

# Non-stoichiometric slabs using chemical potentials in eV
slabgen-energy ./calculations \
  --bulk bulk/POSCAR \
  --chemical-potential Cu=-4.0 \
  --chemical-potential Au=-5.0
```

Equivalent source command: `python Esurf.py ...`.

The analyzer recursively finds directories containing `OUTCAR`, requires a
`CONTCAR` in each, and uses the final `free energy TOTEN` value. It reports both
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

## VASP directory runner

`slab_run.sh` prepares each generated slab directory and can run a calculation:

```bash
# Preview actions without modifying files or running anything
./slab_run.sh --dry-run ase_surfaces_hkl1 bash run.sh

# Copy INCAR, KPOINTS, and run.sh into each POSCAR directory, then run
./slab_run.sh ase_surfaces_hkl1 bash run.sh
```

The script is strict (`set -euo pipefail`), passes the command as an argument
array rather than evaluating a shell string, and **never creates or copies
`POTCAR`**. Place the required `POTCAR` in each calculation directory yourself
before a real run. It refuses to run if a directory is missing `POTCAR`.

## Python API

```python
from slabgen.core import GenerateConfig, generate_slabs, read_bulk

bulk = read_bulk("POSCAR")
config = GenerateConfig(layers=4, vacuum=15.0, relax_top_layers=2)
result = generate_slabs(
    bulk,
    hkls=[(1, 1, 1)],
    output_dir="slabs",
    config=config,
)
print(result.manifest)
```

`generate_slabs` raises typed errors (`ConfigError`, `InputStructureError`,
`OutputExistsError`) for invalid inputs and returns a `GenerationResult` with
records, failures, manifest, and commit status.

## Optional MCP server

Install the extra and launch over stdio:

```bash
python -m pip install -e ".[mcp]"
slabgen-mcp
```

Tools:

- `list_surfaces()`
- `inspect_structure(path)`
- `generate_slabs(input_path, hkls=..., ...)`
- `read_run_summary(output_dir)`
- `calculate_surface_energy(slab_path, slab_outcar, bulk_path, ...)`

Safety defaults:

- `generate_slabs` defaults to `dry_run=True`; pass `dry_run=False` to write.
- Writes are restricted to the server's current working directory by default.
  Set `SLABGEN_MCP_OUTPUT_ROOTS` to a `os.pathsep`-separated list of allowed
  roots (for example, one or more project directories).
- The MCP server never executes shell commands, Slurm jobs, or VASP, and never
  creates or copies `POTCAR`.
- Use the dedicated `read_run_summary` and energy tools for read-only
  inspection/analysis.

## Compatibility wrappers

- `surface_hkl_selector.py` — preferred original entry point; delegates to
  `slabgen.cli.main`.
- `surface_hkl_generator.py` — legacy wrapper; defaults to all seven presets
  when no mode is supplied.
- `build_surf.py` — legacy wrapper around the same unified generator; the old
  fixed-list implementation is retired.
- `Esurf.py` — compatibility wrapper for `slabgen.energy.main`.

## Development

```bash
python -m pytest
ruff check .
```

Tests cover HKL parsing (including the former `2,1,1` interactive bug),
collision-free labels, config/input validation, atomic staged output,
overwrite protection, dry runs, termination output, CLI/wrapper behavior, and
surface-energy calculations.

## Citation and license

MIT License; see `LICENSE`. Citation metadata is in `CITATION.cff`.
