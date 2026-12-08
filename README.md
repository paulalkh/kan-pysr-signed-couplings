# KAN–PySR Signed Structure

Research code and benchmark results accompanying the paper *Kolmogorov–Arnold Networks and Symbolic Regression for Signed Structural Inference in Nonlinear ODEs*.

## Repository contents

### Code

The repository contains the frozen pipeline modules used in the paper:

- `arbiter`
- `assemble`
- `benchmark`
- `config`
- `encoder`
- `jacobian`
- `kan_ode`
- `knockout`
- `logic`
- `phase_transitions`
- `pipeline`
- `selection`
- `symbolic_regr`

It also includes the small helper modules imported by these components, `requirements.txt`, and the script used to rebuild the paper tables.

### Data and results

The repository contains:

- `paper1_segment_euler` pickle and CSV files
- Paper tables
- Lorenz–96 overnight tables
- Publication figures

## Third-party dependencies

The pipeline depends on third-party software, including PySR, NumPy, SciPy, SymPy, PyTorch, Matplotlib, NetworkX, and `efficient-kan`.

These projects retain their respective licences and copyrights. Their inclusion as dependencies does not transfer ownership to this repository.

## Scope

This repository contains the code and materials associated with Paper 1. It does not contain the separate thesis project, World3 materials, Paper 2 or v3 materials, or the manuscript source files.

## Licences

- **Code:** MIT License
- **Data and documentation:** Creative Commons Attribution 4.0 International (CC BY 4.0)

Code copyright:

Copyright (c) 2026 P. Kordes

See `LICENSE` and `LICENSE-DATA` for the complete licence texts.
