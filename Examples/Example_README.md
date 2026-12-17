# Example: small_system

A minimal example demonstrating the QCI setup and workflow for a simple conformational transition of an RNA dinucleotide. The QCI run takes approximately 1 s on a laptop CPU.

A larger system, the HIV TAR stem-loop, is provided in [`../tar_gs-es`](../tar_gs-es).

## Directory layout

```
small_system/
├── QCI_params.dat         # QCI input parameter file
├── input/                 # starting files; the example is run here
│   └── 01_setup/
│       ├── start/         # input.pdb, leap.in
│       └── finish/        # input.pdb, leap.in
└── reference/             # completed example
    ├── 01_setup/          # end-point preparation, including generated files
    ├── 02_input/          # QCI input files
    └── 03_run/            # QCI input files and output of a completed run
```

Steps 1–3 prepare the QCI input from the end-point structures. To run QCI directly from the prepared input, see [Running from prepared input](#running-from-prepared-input).

## Environment

The example can be run directly in `input/`, or in a copy of `small_system` if the repository is to remain unchanged. The commands start from `small_system/input`; changes of directory are shown explicitly.

The commands assume that QCI-library is located in the home directory; adjust the paths as needed. The QCI executable is then:

```bash
~/QCI-library/standaloneQCI/build/QCI
```

## 1. Amber topology and coordinates

```bash
cd 01_setup/start
tleap -f leap.in
```

tleap builds the Amber representation of the structure in `input.pdb`, using the force field specified in `leap.in` (here, OL3). Atoms missing from the PDB file, such as hydrogens, are added, and the atoms are written in the order defined by the topology. Warnings about added or unknown atoms are reported in `leap.log`.

Three of the files written are used in the following steps:

- `coords.inpcrd`: the coordinates, which are converted to the QCI `start` file:

  ```bash
  python3 ~/QCI-library/scripts/inpcrd2start.py coords.inpcrd start
  ```

- `coords.prmtop`: the Amber topology, which QCI uses to define the topology of its constraints.
- `conf.pdb`: the structure with AMBER atom names, used to create the permutation file in step 2.

The same procedure is repeated for the other end point (`finish/`):

```bash
cd ../finish
tleap -f leap.in
python3 ~/QCI-library/scripts/inpcrd2start.py coords.inpcrd finish
```

## 2. Permutation file

QCI requires a `perm.allow` file, which defines the permutations of equivalent atoms. It is created with the Python script `scripts/PermAllow/create_perm_allow.py`, which supports canonical amino acids and nucleic acids with AMBER atom names. The input is the PDB file written by tleap in step 1:

```bash
python3 ~/QCI-library/scripts/PermAllow/create_perm_allow.py conf.pdb
cd ../..
```

## 3. QCI input directory

Create a new directory, in `small_system/input`, to contain all the files needed to run QCI:

```bash
mkdir 02_input
```

Files needed in `02_input`:

- `start`
- `finish`
- `perm.allow` (created in either `start/` or `finish/`)
- `coords.prmtop` (the `start/` and `finish/` versions contain the same topology, so only one is needed)
- `QCI_params.dat` (provided in `small_system/`)

## 4. QCI run

Finally, run QCI:

```bash
cp -r 02_input 03_run
cd 03_run
~/QCI-library/standaloneQCI/build/QCI QCI_params.dat > output
```

## 5. Output

### Log file

```bash
tail output
```

The end of the log file should report that the simulation has converged.

### Interpolation in VMD

```bash
vmd -parm7 coords.prmtop -xyz int.xyz
```

## Running from prepared input

To run QCI without steps 1–3, the prepared input in `reference/02_input` can be used:

```bash
cd ~/QCI-library/Examples/small_system/input
cp -r ../reference/02_input 03_run
cd 03_run
~/QCI-library/standaloneQCI/build/QCI QCI_params.dat > output
```