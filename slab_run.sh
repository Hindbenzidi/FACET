#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: ./slab_run.sh [--dry-run] SLABS_DIR COMMAND [ARGS...]

Prepare each generated slab directory under SLABS_DIR and optionally run a
calculation in it.

  SLABS_DIR        Directory containing generated POSCAR directories (for
                   example ase_surfaces_hkl1)
  COMMAND [ARGS]   Command executed inside each slab directory, for example:
                   ./slab_run.sh ase_surfaces_hkl1 bash run.sh

The script copies INCAR, KPOINTS, and run.sh from the current directory into
each slab directory. It NEVER creates or copies POTCAR: place the required
POTCAR in every calculation directory yourself before running. Use --dry-run
to print the planned actions without modifying or running anything.
EOF
}

dry_run=0
while (( $# > 0 )); do
    case "$1" in
        --dry-run)
            dry_run=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            break
            ;;
        -*)
            echo "Error: unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
        *)
            break
            ;;
    esac
done

if (( $# < 2 )); then
    usage >&2
    exit 2
fi

slabs_dir="$1"
shift
run_command=("$@")

required_files=("INCAR" "KPOINTS" "run.sh")
for file in "${required_files[@]}"; do
    if [[ ! -f "$file" ]]; then
        echo "Error: required template file not found in $(pwd): $file" >&2
        exit 1
    fi
done

if [[ ! -d "$slabs_dir" ]]; then
    echo "Error: slab directory not found: $slabs_dir" >&2
    exit 1
fi

mapfile -d '' poscar_files < <(find "$slabs_dir" -type f -name POSCAR -print0 | sort -z)
if (( ${#poscar_files[@]} == 0 )); then
    echo "Error: no POSCAR files found under $slabs_dir" >&2
    exit 1
fi

# Preflight all destinations before modifying any directory or launching jobs.
if (( ! dry_run )); then
    for poscar in "${poscar_files[@]}"; do
        slab_dir="$(dirname -- "$poscar")"
        if [[ ! -f "$slab_dir/POTCAR" ]]; then
            echo "Error: POTCAR is missing in $slab_dir. This script does not create or copy POTCAR; place the required POTCAR there yourself before running." >&2
            exit 1
        fi
    done
fi

for poscar in "${poscar_files[@]}"; do
    slab_dir="$(dirname -- "$poscar")"

    if (( dry_run )); then
        printf '[dry-run] copy %s to %s\n' "${required_files[*]}" "$slab_dir"
        printf '[dry-run] require user-provided POTCAR in %s\n' "$slab_dir"
        printf '[dry-run] (cd %q &&' "$slab_dir"
        printf ' %q' "${run_command[@]}"
        printf ')\n'
        continue
    fi

    for file in "${required_files[@]}"; do
        cp -- "$file" "$slab_dir/$file"
    done

    echo "Running in $slab_dir: ${run_command[*]}"
    (cd "$slab_dir" && "${run_command[@]}")
done

if (( dry_run )); then
    echo "Dry run complete; no files were modified or calculations run."
else
    echo "All slab calculations finished."
fi
