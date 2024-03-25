from ase.io import read, write  # Assuming ASE is used, adjust imports as necessary
from ase.build import surface

# Read the structure from POSCAR
bulk = read('CONTCAR')  # Replace 'POSCAR' with your actual file path

# Define the Miller indices for different surfaces
miller_indices_list = [
    (1, 1, 1),
    (1, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (1, 0, 1),
    (0, 1, 1),
    (0, 1, 1)  # This is repeated; consider removing if not needed.
]

# Define the size of the slab and the amount of vacuum
slab_size = 4  # Number of layers
vacuum = 10.0  # Vacuum padding in Angstroms

# Loop through the Miller indices and create each slab
for i, miller_indices in enumerate(miller_indices_list, start=1):
    slab = surface(bulk, miller_indices, slab_size)
    slab.center(vacuum=vacuum, axis=2)
    # Save the slab to a new POSCAR file, each with a unique identifier
    write(f'CoWO4_slab_{i}.vasp', slab)  # Corrected file naming to include index
