#!/bin/bash

# List of slab files
slab_files=("slab_001.vasp" "slab_010.vasp" "slab_011.vasp" "slab_100.vasp" "slab_101.vasp" "slab_110.vasp" "slab_111.vasp")

# Input files to be copied into each folder
input_files=("INCAR" "KPOINTS" "POTCAR" "run.sh")

# Prompt the user for the command to run the calculation
read -p "Please enter the command to run the calculation (e.g., bash run.sh): " run_command

# Create folders, move files, rename slab files, and run calculations
for slab_file in "${slab_files[@]}"; do
    # Extract the slab name without extension
    slab_name="${slab_file%.vasp}"
    
    # Create a folder with the slab name
    mkdir -p "$slab_name"
    
    # Copy input files into the folder
    for input_file in "${input_files[@]}"; do
        cp "$input_file" "$slab_name/"
    done
    
    # Move and rename the slab file to POSCAR within the folder
    cp "$slab_file" "$slab_name/POSCAR"
    
    # Change to the folder and run the calculation
    cd "$slab_name"
    $run_command
    cd ..
done

echo "All calculations have been submitted."
