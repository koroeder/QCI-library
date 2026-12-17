# QCI user guide

This guide covers installation, preparation of a new system, and analysis of the output. A step-by-step walkthrough is provided in the [small_system example](../Examples/small_system/README.md). All input parameters are described in the [Parameter reference](Parameter_options.md).

## Contents

1. [Installation](#installation)
2. [Getting started](#getting-started)
3. [Preparing a new system](#preparing-a-new-system)
4. [Output files](#output-files)
5. [Analysing the output](#analysing-the-output)

## Installation

### Requirements

- gfortran ≥ 4.7.4 (other compilers: nagfor ≥ 6.0.1028, ifort, pgi)
- CMake ≥ 3.5
- BLAS and LAPACK
- Python 3 (for the input preparation scripts)
- AmberTools (tleap) to create the topology
- Optional: VMD and gnuplot for visualisation

On Ubuntu, the build dependencies can be installed with:

```bash
sudo apt install gfortran make cmake liblapack-dev libopenblas-dev
```

On clusters using environment modules, the compiler and libraries must be loaded **before** running CMake. If the loaded modules are changed later, the `build` directory must be deleted and the steps below repeated.

### Building

1. Clone the repository:

    ```bash
    git clone https://github.com/koroeder/QCI-library.git

    ```

2. Create a build directory:

    ```bash
    cd QCI-library/standaloneQCI
    mkdir build && cd build
    ```

3. Configure and compile:

    ```bash
    FC=gfortran cmake ..
    make
    ```

The executable `QCI` is created in `QCI-library/standaloneQCI/build/`. The commands in this guide assume that QCI-library is located in the home directory; adjust the paths as needed.

## Getting started

The [small_system example](../Examples/small_system/README.md) demonstrates the complete workflow on an RNA dinucleotide, from the end-point PDB structures to the QCI run, with a completed reference for comparison. It is recommended as a first run before preparing a new system.

## Preparing a new system

### Requirements for the system

- **One molecule only.** QCI interpolates a single molecule. Solvent, ions and any other molecules must be removed from the PDB files.
- **Same atom order.** `start` and `finish` must contain the same atoms in the same order. Building both end points from the same sequence with the same tleap input ensures this.
- **Force field.** The leaprc appropriate for the molecule is used, e.g. `leaprc.RNA.OL3` for RNA, `leaprc.DNA.OL15` for DNA, or `leaprc.protein.ff14SB` for proteins.

### Workflow

The steps below are carried out for each end point, in separate `start/` and `finish/` directories, as in the [small_system example](../Examples/small_system/README.md).

**1. Amber topology and coordinates.** A tleap input file, `leap.in`, for an RNA:

```
source leaprc.RNA.OL3
mol = loadpdb input.pdb
saveamberparm mol coords.prmtop coords.inpcrd
savepdb mol conf.pdb
quit
```

```bash
tleap -f leap.in
```

Warnings about added or unknown atoms are reported in `leap.log`. The two `coords.prmtop` files describe the same topology, so only one is needed for QCI.

**2. Conversion to QCI coordinate format.** The `start` and `finish` files contain only the x, y, z coordinates of each atom, one atom per line, in the same atom order. The script `scripts/inpcrd2start.py` converts an Amber `inpcrd` file to this format:

```bash
python3 ~/QCI-library/scripts/inpcrd2start.py coords.inpcrd start    # in start/
python3 ~/QCI-library/scripts/inpcrd2start.py coords.inpcrd finish   # in finish/
```

**3. Permutation file.** The `perm.allow` file, which defines the permutations of equivalent atoms, is created from the PDB file written by tleap. The script supports canonical amino acids and nucleic acids with AMBER atom names. It needs to be run for one end point only:

```bash
python3 ~/QCI-library/scripts/PermAllow/create_perm_allow.py conf.pdb
```

**4. QCI input directory.** The run directory contains:

- `start`
- `finish`
- `perm.allow`
- `coords.prmtop`
- `QCI_params.dat` (see [Parameters](#parameters))

**5. QCI run.**

```bash
~/QCI-library/standaloneQCI/build/QCI QCI_params.dat > output
```

### Parameters

The `QCI_params.dat` file provided in `Examples/small_system` is suitable for most systems with minimal changes. The parameters that usually need to be adjusted are:

| Keyword | Description and guidance |
|---|---|
| `NIMAGES` | Number of images. Depends on the distance between the end points and the complexity of the system; 50 is a reasonable initial value for a system of ~1000 atoms. If the interpolation does not converge or does not appear smooth in VMD, increase the number of images. |
| `MAXITERATIONS` | Maximum number of iterations. Should be at least the number of atoms, ideally more, e.g. 2000 for a system of 1000 atoms. |
| `DUMPXYZ` | Output interval for the xyz trajectory: coordinates are written every `DUMPXYZ` iterations. Increase this value for larger systems to limit the output size. |

All other parameters are described in the [Parameter reference](Parameter_options.md).

## Output files

| File | Contents |
|---|---|
| `output` | Log file (standard output redirected) |
| `int.xyz` | Interpolated images, one frame per image, in xyz trajectory format |
| `int.EofS` | Energy along the band (dimensionless units) |

<!-- TODO: describe the columns of int.EofS -->

### Input file formats

| File | Contents |
|---|---|
| `start`, `finish` | x, y, z coordinates only, one atom per line, same atom order in both files |
| `perm.allow` | Permutations of equivalent atoms (generated by script) |
| `coords.prmtop` | Amber topology |
| `QCI_params.dat` | QCI parameters, see [Parameter reference](Parameter_options.md) |

## Analysing the output

### Convergence

```bash
tail output
```

The end of the log file reports whether the simulation has converged.

### Image distances and energy profile

Gnuplot scripts for the default output are provided:
<!-- TODO: say which directory the scripts are in and whether they must be run from the run directory -->

```bash
gnuplot -p plot_image_dist.txt
gnuplot -p plot_energy_profile.txt
```

### Interpolation in VMD

```bash
vmd -parm7 coords.prmtop -xyz int.xyz
```

Each frame is one image, so playing the trajectory shows the interpolated path from start to finish.

### Energy terms during the run

Total energy vs step:

```bash
awk '/E total/{print $4}' output | gnuplot -p -e "set xlabel 'Step'; set ylabel 'Energy'; set nokey; plot '-' u 1 w p pt 6"
```

Column mapping for the energy types in the output:

- E total: 4
- RMS: 6
- E rep: 9
- E constr: 12

E spring:

```bash
awk '/E spring/{print $3}' output | gnuplot -p -e "set xlabel 'Step'; set ylabel 'Energy'; set nokey; plot '-' u 1 w p pt 6"
```

Use column 6 for E dih.

