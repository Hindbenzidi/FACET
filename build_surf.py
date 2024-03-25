#!/usr/bin/env python

from ase.io import read, write  # Ensure ASE and its components are imported
from ase.build import surface

# Prompt for the filename
file_name = input("Enter the filename (POSCAR, CONTCAR, or any .vasp file): ").strip()

# Validate the file extension if needed
if not (file_name.endswith('.vasp') or file_name in ["POSCAR", "CONTCAR"]):
    print("Invalid file name. Please ensure the file is a VASP input file (.vasp, POSCAR, or CONTCAR).")
    exit(1)

# Read the structure from the specified file
bulk = read(file_name)

# Prompt for slab size and vacuum
try:
    slab_size = int(input("Enter the number of layers for the slab size: "))
    vacuum = float(input("Enter the vacuum padding in Angstroms: "))
except ValueError:
    print("Invalid input for slab size or vacuum. Please enter numeric values.")
    exit(1)

# Define the Miller indices for different surfaces
miller_indices_list = [
    (1, 1, 1),
    (1, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (1, 0, 1),
    (0, 1, 1),
]

# Loop through the Miller indices and create each slab
for i, miller_indices in enumerate(miller_indices_list, start=1):
    slab = surface(bulk, miller_indices, slab_size)
    slab.center(vacuum=vacuum, axis=2)
    # Save the slab to a new file, each with a unique identifier
    output_filename = f'slab_{i}_{slab_size}layers_{vacuum}Ang.vasp'
    write(output_filename, slab)

print("Slab generation complete.")
