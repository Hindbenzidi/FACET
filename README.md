# material-science-slab-generator

Scripts for generating material science slabs with different Miller indices using ASE and VASP.

---

# surface_hkl_selector

ASE-based slab generator with interactive Miller index selection and crystallographic family expansion.  
Writes one VASP POSCAR per surface, with selective dynamics (top layers free, bulk fixed).

---

## Requirements

- Python ≥ 3.8
- [ASE](https://wiki.fysik.dtu.dk/ase/)
- NumPy

---

## Usage

```bash
python surface_hkl_selector.py [POSCAR] [options]
```

Default input file is `POSCAR` in the current directory.

### Modes

| Command | Behaviour |
|---|---|
| `python surface_hkl_selector.py` | Interactive menu |
| `python surface_hkl_selector.py --hkl 1 1 1` | Single surface, non-interactive |
| `python surface_hkl_selector.py --hkl 1 -1 -1` | Negative indices supported |
| `python surface_hkl_selector.py --all` | All 7 preset surfaces, no prompt |

---

## Interactive menu

```
Available surfaces (preset Miller indices):
  [1]  001
  [2]  010
  [3]  011
  [4]  100
  [5]  101
  [6]  110
  [7]  111
  [a]  all (7 surfaces)

  Custom HKL    : 211  -111  1-11  -2 1 1
  Family {hkl}  : {111}  {211}  (all sign+permutation variants)
  Combine       : 1,3,211,{110}
```

### Input formats

| Input | Parsed as |
|---|---|
| `3` | preset 011 (menu pick) |
| `211` | custom (2,1,1) |
| `-111` | (-1,1,1) |
| `1-11` | (1,-1,1) |
| `-1 1 1` | (-1,1,1) — space-separated triplet |
| `{111}` | all 8 members: every ±1±1±1 combination |
| `{211}` | all 24 members: all permutations of (±2,±1,±1) |
| `{110}` | 12 members |
| `1,{211},-111` | mix of preset + family + single negative |
| `a` | all 7 presets |

Family `{hkl}` generates every unique permutation of the index magnitudes with all sign combinations — equivalent to the crystallographic `{hkl}` notation.

---

## Output

All files are written under `--output-dir` (default: `ase_surfaces_hkl1/`):

```
ase_surfaces_hkl1/
├── 111/
│   ├── POSCAR
│   ├── summary.json
│   └── slab.cif          (if --write-cif)
├── m111/                  # (-1,1,1)  — 'm' = bar notation
├── 1m11/                  # (1,-1,1)
├── surface_summary.csv
└── run_manifest.json
```

Negative indices use `m` prefix in folder names (`m111` = $\bar{1}11$).

---

## Options

| Option | Default | Description |
|---|---|---|
| `input_path` | `POSCAR` | Input structure file (POSCAR, CONTCAR, CIF) |
| `-o / --output-dir` | `ase_surfaces_hkl1` | Output directory |
| `--layers` | 4 | Number of real atomic layers to keep |
| `--vacuum` | 15.0 Å | Total vacuum thickness |
| `--supercell-a` | 1 | Repeat along surface **a** |
| `--supercell-b` | 1 | Repeat along surface **b** |
| `--relax-top-layers` | 2 | Top N layers set free (selective dynamics) |
| `--layer-tolerance` | 0.35 Å | Max z-gap within one atomic layer |
| `--max-ase-repeats` | 8 | Max temporary ASE repeats to find enough layers |
| `--terminations` | off | Generate all unique termination candidates |
| `--hkl H K L` | — | Single surface, skip interactive prompt |
| `--all` | off | All 7 presets, skip interactive prompt |
| `--write-cif` | off | Also write `slab.cif` |

---

## Examples

```bash
# interactive selection from POSCAR in current dir
python surface_hkl_selector.py

# (211) slab, 6 layers, 2×2 supercell
python surface_hkl_selector.py POSCAR --hkl 2 1 1 --layers 6 --supercell-a 2 --supercell-b 2

# negative index
python surface_hkl_selector.py CONTCAR --hkl 1 -1 -1 --terminations

# 20 Å vacuum, write CIF
python surface_hkl_selector.py my.cif --hkl 1 1 0 --vacuum 20 --write-cif
```

---

## Relation to `surface_hkl_generator.py`

`surface_hkl_selector.py` is an extended version of `surface_hkl_generator.py`.  
All slab-building logic is identical; the additions are:

- Interactive HKL selection menu
- Negative Miller index input (`-111`, `1-11`, `-1 1 1`)
- Crystallographic family expansion (`{hkl}`)
- `m`-prefix folder naming for negative indices
