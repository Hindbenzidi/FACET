# material-science-slab-generator
Scripts for generating material science slabs with different Miller indices

# 1- Surface Slab Generator

This repository contains a Python script for generating surface slabs of materials with specified Miller indices using ASE (Atomic Simulation Environment). The script reads a material's structure from a POSCAR file, creates slabs for different surfaces based on the Miller indices, and saves each slab to a VASP file.

## Features

- Reads material structure from a POSCAR file.
- Generates surface slabs for specified Miller indices.
- Configurable number of layers and vacuum padding.
- Saves each slab to a uniquely named VASP file.

## Prerequisites

Before you run the script, ensure you have Python and ASE installed. You can install ASE using pip:

```bash
pip install ase
