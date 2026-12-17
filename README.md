# QCI: Standalone Quasi-Continuous Interpolation

Generates an initial pathway between two configurations of the same biomolecule (protein, DNA or RNA), as a starting point for methods such as transition-path searches or umbrella sampling.

https://github.com/user-attachments/assets/b5e576a8-1d54-4662-b727-6894592792a0

*QCI interpolation of the HIV-1 TAR RNA stem-loop from the ground state to the excited state.*

## Requirements
- **Inputs**: Amber topology (prmtop) and coordinates of the two end states of a single molecule in vacuum (no solvent or ions). Both end states must have the same atom order.
- **Build**: gfortran/ifx, CMake ≥ 3.5, BLAS and LAPACK.

## Getting started

- **[Quick start guide](docs/User_guide.md)**
- **[Examples](Examples/)**: Example systems
- **[Parameter reference](docs/Parameter_options.md)**: all available input parameters

## Citing QCI

If you use this code in published work, please cite the papers listed in
[ACKNOWLEDGEMENTS](ACKNOWLEDGEMENTS.md).

## License

GPL-2.0-or-later. See [LICENSE](LICENSE).
