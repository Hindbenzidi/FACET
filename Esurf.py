#!/usr/bin/env python3
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


# Constants for conversion
eV_to_J = 1.602e-19  # Conversion from eV to J
Å2_to_m2 = 1e20  # Conversion from Å² to m²
J_to_mJ = 1000  # Conversion from J to mJ

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["text.usetex"] = False
FONTSIZE = 14

# Function definitions (check_convergence, validate_slab, extract_total_energy,
# extract_surface_area, count_atoms) remain the same
# Function to check convergence in OUTCAR
def check_convergence(outcar_path):
    with open(outcar_path, 'r') as file:
        for line in file:
            if 'reached required accuracy' in line:
                return True
    return False

# Function to validate slab thickness and vacuum space
# This is a simplified example and might need to be adapted to your specific needs
def validate_slab(contcar_path):
    try:
        with open(contcar_path, 'r') as file:
            lines = file.readlines()

            # Find the line number where atomic coordinates start
            start_line = 0
            for i, line in enumerate(lines):
                if line.strip().isdigit() or line.strip().replace(' ', '').isdigit():
                    start_line = i + 1
                    break

            if start_line == 0:
                return False  # Could not find the start of atomic coordinates

            # Extract z-coordinates of atoms
            z_coords = [float(line.split()[2]) for line in lines[start_line:] if line.strip()]
            thickness = max(z_coords) - min(z_coords)

            # Check if thickness and vacuum space are adequate
            return thickness > 10  # Example criterion: slab thickness > 10 Å
    except Exception as e:
        print(f"Error in validate_slab: {e}")
        return False

# Function to extract total energy from the OUTCAR file
def extract_total_energy(outcar_path):
    total_energy = None
    with open(outcar_path, 'r') as file:
        for line in file:
            if 'free  energy   TOTEN' in line:
                total_energy = float(line.split()[-2])  # Energy is typically the second last element in this line
    return total_energy

# Function to extract lattice vectors and calculate surface area from the CONTCAR file
def extract_surface_area(contcar_path):
    lattice_vectors = []
    with open(contcar_path, 'r') as file:
        lines = file.readlines()
        for i in range(2, 5):
            vector = [float(x) for x in lines[i].split()]
            lattice_vectors.append(vector)
    a = np.array(lattice_vectors[0])
    b = np.array(lattice_vectors[1])
    surface_area = np.linalg.norm(np.cross(a, b))
    return surface_area

# Function to count the number of atoms in the slab
def count_atoms(contcar_path):
    with open(contcar_path, 'r') as file:
        lines = file.readlines()
        atom_counts = [int(x) for x in lines[6].split()]
        total_atoms = sum(atom_counts)
    return total_atoms

def plot_surface_energies(surfaces, surface_energies):
    # Set the bar width
    # bar_width = 0.35

    # Sorting the surface energies in ascending order for plotting
    sorted_indices = np.argsort(surface_energies)
    sorted_surfaces = np.array(surfaces)[sorted_indices]
    sorted_energies = np.array(surface_energies)[sorted_indices]

    # Setting the seaborn style for a polished look
    sns.set_theme(style="whitegrid")

    # Creating the barplot with seaborn
    plt.figure(figsize=(10, 6))
    barplot = sns.barplot(
        x=sorted_surfaces, y=sorted_energies, palette="coolwarm", orient="v"
    )

    # Annotating each bar with the value of energy
    for bar in barplot.patches:
        height = bar.get_height()
        plt.text(
            bar.get_x() + bar.get_width() / 2.0,
            height,
            f"{height:.2f}",
            ha="center",
            va="bottom",
        )

    # Set the labels and title
    plt.xlabel("Surface", fontweight="bold", fontsize=12)
    plt.ylabel("Surface Energy (eV/Å²)", fontweight="bold", fontsize=12)
    plt.title("Surface Energy for Different Surfaces", fontweight="bold", fontsize=14)
    plt.xticks(rotation=45)  # Rotate surface names for better readability

    # Save the figure
    image_file_path = "./surface_energies.svg"
    plt.savefig(image_file_path, dpi=300, bbox_inches="tight")
    # Show the plot
    plt.show()

    return image_file_path

def calculate_surface_energies():
    # Prompt for total energy and number of atoms for the bulk calculation
    total_energy_bulk = float(
        input("Enter the total energy for the bulk calculation (in eV): ")
    )
    num_atoms_bulk = int(input("Enter the number of atoms for the bulk calculation: "))

    # Calculate the energy per formula unit in the bulk
    energy_per_formula_unit_bulk = total_energy_bulk / num_atoms_bulk

    # Directory settings
    base_dir = "./"  # Current directory

    # Automatically list all directories (surfaces) in the current directory
    surfaces = [
        name
        for name in os.listdir(base_dir)
        if os.path.isdir(os.path.join(base_dir, name))
    ]

    # List to store the results
    results = []

    # Loop over each surface folder
    for surface in surfaces:
        surface_dir = os.path.join(base_dir, surface)
        outcar_path_surface = os.path.join(surface_dir, "OUTCAR")
        contcar_path_surface = os.path.join(surface_dir, "CONTCAR")
        if os.path.exists(outcar_path_surface) and os.path.exists(contcar_path_surface):
            total_energy_surface = extract_total_energy(outcar_path_surface)
            surface_area = extract_surface_area(contcar_path_surface)
            num_atoms_surface = count_atoms(contcar_path_surface)

            # Calculate the surface energy in eV/Å² and convert it to mJ/m²
            surface_energy_eV_Å2 = (
                total_energy_surface - num_atoms_surface * energy_per_formula_unit_bulk
            ) / (2 * surface_area)
            surface_energy_mJ_m2 = surface_energy_eV_Å2 * eV_to_J * Å2_to_m2 * J_to_mJ

            results.append(
                {
                    "Surface": surface,
                    "Surface Energy (eV/Å²)": surface_energy_eV_Å2,
                    "Surface Energy (mJ/m²)": surface_energy_mJ_m2,
                }
            )
        else:
            results.append(
                {
                    "Surface": surface,
                    "Surface Energy (eV/Å²)": "Data Missing",
                    "Surface Energy (mJ/m²)": "Data Missing",
                }
            )

    # Creating a DataFrame from the results
    surface_energies_df = pd.DataFrame(results)
    print(surface_energies_df)
    # Extracting surface energy values for plotting
    surface_energies = [result["Surface Energy (eV/Å²)"] for result in results]
    return surfaces, surface_energies

# Call your main function or workflow
if __name__ == "__main__":
    # Call the function
    base_dir = "./"  # Current directory
    surfaces, surface_energies = calculate_surface_energies()

    # Assuming surfaces and surface_energies are already defined
    plot_surface_energies(surfaces, surface_energies)
