# AFMPB (`afmpb_reactionPhi` — Intel Cilk Plus Version)

**AFMPB** (*Adaptive Fast Multipole Poisson–Boltzmann Solver*) solves the linearized Poisson–Boltzmann (PB) equation for biomolecular systems using a parallelized **boundary element method (BEM)** accelerated by the **adaptive fast multipole method (AFMM)**, as described by Zhang, Peng, Huang, Pitsianis, Sun, and Lu (*Computer Physics Communications*, 2015). This repository preserves the **Intel Cilk Plus (`icc` / `ifort` / `libcilkrts`) solver implementation** with atomic reaction field potential output (`Phi_RE`) and adopts the unified **Command-Line & Config Parameters** interface (`--input`, `--epsmol`, `--epssol`, `--concentration`, `--temperature`, `--pqr`, `--meshfile`, `--logfile`, `--threads`, `--writeSurfacePotential`, `--writeReactionField`).

## Overview

AFMPB computes electrostatic solvation free energies, molecular surface potentials, and reaction field potentials (`Phi_RE`) at atomic coordinates from a `.pqr` structure file and a closed triangular surface mesh (`.off` or `.msms`, or via built-in `automesh`):

* **Parallel AFMM-Accelerated BEM**: Uses Intel Cilk Plus (`-lcilkrts`) for shared-memory parallelism across multi-core CPUs.

* **Unified CLI & Config Interface**: Supports both configuration files (`input.txt`) and command-line flags (where CLI flags override file entries), plus `--check-input`, `--help`, and `--version`.

* **Reaction Field Potential Extension**: Supports `--writeReactionField` / `writeReactionField` to export scalar reaction potentials at every atomic site (`Atom_Index X Y Z Phi_RE`).

## Repository Structure

| Path | Description | 
| ----- | ----- | 
| `Makefile` | Intel compiler build script (`icc` + `ifort` + `-lcilkrts`) | 
| `module.sh` | Example HPC environment module command (`module load compiler/intel/2020`) | 
| `src/` | C (Cilk Plus / AFMM / BEM / unified CLI config) and Fortran (`sparskit.f`, `ribesl.f`, `dgamma.f`) source files | 
| `include/` | C header files (`afmpb.h`, `adap_fmm.h`, `afmpb-config.h`) | 
| `build/.gitkeep` | Build object directory required by `Makefile` | 
| `example/` | Sample inputs (`input.txt`, `adp.pqr`, `adp_1.0_1.0.off`, `1atom.pqr`, `1sphere2562.off`) | 
| `docs/REFERENCE.md` | Reference paper citation, BibTeX entry, and DOI link | 
| `man.doc` | Original package notes | 
| `LICENSE.txt` | Original license notice (GNU GPL v2 or later) | 
| `README.md` | Documentation and usage guide | 

## System Requirements & Intel Cilk Plus Runtime

* **Operating System**: Linux (`x86_64`).

* **Compiler & Runtime**: **Intel Parallel Studio XE / Intel Classic Compilers (`icc` + `ifort`, e.g., Intel 2018–2020)** providing **`libcilkrts.so.5`**.

  * *Important*: Intel removed Cilk Plus and `libcilkrts` starting from Intel oneAPI 2021+. On clusters with environment modules, load a compatible Intel 2020 (or earlier) toolchain (see `module.sh`):

```
module load compiler/intel/2020


```

* Before running `afmpb`, ensure `libcilkrts.so.5` is on your `LD_LIBRARY_PATH`:

```
export LD_LIBRARY_PATH="$(dirname "$(locate libcilkrts.so.5 | grep intel64 | head -n 1)"):$LD_LIBRARY_PATH"


```

## Building from Source

From the repository root:

```
mkdir build 
make


```

This compiles `src/*.c` with `icc -O3 -std=c99`, `src/*.f` with `ifort -O3`, and links `./afmpb` with `-nofor_main -lcilkrts` (and copies `afmpb` into `example/`).

Optional `Makefile` source-toggle targets from the original distribution:

| Target | Effect on `src/afmpb-solve.c` | 
| ----- | ----- | 
| `make 63` | Enable relaxation GMRES (`ac[numiter+1]=3;`) | 
| `make 66` | Disable relaxation GMRES (`ac[numiter+1]=6;`) | 
| `make 00` | Enable singular integration term (`A[i][it] = kap/16*arep[ell];`) | 
| `make 01` | Set singular integration term to `0.0` (default) | 

## Quick Start

### 1. Run the Included ADP Example (Config File)

```
cd example
../afmpb input.txt


```

`example/input.txt` uses:

```
epsmol 2.0
epssol 80.0
concentration 100
temperature 300
pqr adp.pqr
meshfile adp_1.0_1.0.off off
logfile adp-output-150M.txt
threads 8
writeSurfacePotential adp.dat
writeReactionField adp-reacPhi.txt


```

> Note: `concentration 100` sets the ionic strength to **100 mM (0.100 M)**; `150M` in `adp-output-150M.txt` is only a filename label.

### 2. Run via Command-Line Options

You can pass all parameters directly on the command line (or override individual keys from an input file):

```
cd example
../afmpb \
  --epsmol 2.0 --epssol 80.0 \
  --concentration 100 --temperature 300 \
  --pqr adp.pqr --meshfile adp_1.0_1.0.off off \
  --logfile adp-output-150M.txt --threads 8 \
  --writeSurfacePotential adp.dat \
  --writeReactionField adp-reacPhi.txt


```

Quick single-atom sphere smoke test:

```
cd example
../afmpb --epsmol 2.0 --epssol 80.0 --concentration 100 --temperature 300 \
  --pqr 1atom.pqr --meshfile 1sphere2562.off off \
  --logfile sphere.log --threads 2 \
  --writeSurfacePotential no --writeReactionField sphere_reacPhi.txt


```

Validate configuration without running the solver, or print full CLI help:

```
cd example
../afmpb --input input.txt --check-input
../afmpb --help


```

## Command-Line & Config Parameters

| Parameter | Default | Description | 
| ----- | ----- | ----- | 
| `--input <FILE>` | `./input.txt` | Configuration file path (`-` reads from `stdin`) | 
| `--epsmol <REAL>` | `2` | Solute interior relative permittivity | 
| `--epssol <REAL>` | `80` | Solvent exterior relative permittivity | 
| `--concentration <REAL>` | `150` | Salt concentration in `mM` | 
| `--temperature <REAL>` | `300` | Temperature in `K` | 
| `--pqr <FILE>` | Required | Input `.pqr` file (coordinates in Å, charges, radii) | 
| \`--meshfile  off | msms\` | Required | 
| `--logfile <FILE>` | `output.txt` | Output log file (parameters, GMRES convergence, solvation energy, timing) | 
| `--threads <INT>` | `1` | Number of Cilk worker threads | 
| `--writeSurfacePotential <FILE>` | `no` | Output surface potential file (`no` disables) | 
| `--writeReactionField <FILE>` | `no` | Output atomic reaction potential file (`no` disables) | 

## Output Files & Reference Results (`adp.pqr`)

| Output File | Contents | 
| ----- | ----- | 
| Log file (`--logfile`) | Input summary, GMRES exit status (`0`), total/polar/nonpolar solvation free energy (`kcal/mol`), and timings | 
| Surface potential (`--writeSurfacePotential`) | Surface node coordinates, normals, normal derivative of potential, and surface potential (AFMPB extended format) | 
| Reaction field (`--writeReactionField`) | Five columns: `% Atom_Index X Y Z Phi_RE` (coordinates in `Å`, scalar reaction potential `Phi_RE` in `kcal/(mol·e)`) | 

All relative paths are resolved against the current working directory, and existing output files with the same name are overwritten. For the included ADP example (`39` atoms, `15,264` surface nodes, `30,524` triangles, `100 mM` salt, `300 K`), the polar solvation free energy is approximately **`-2.58277e+02 kcal/mol`**.

## Citation

If you use AFMPB in your research, please cite:

```
@article{zhang2015afmpb,
  title     = {Parallel AFMPB solver with automatic surface meshing for calculation of molecular solvation free energy},
  author    = {Zhang, Bo and Peng, Bo and Huang, Jingfang and Pitsianis, Nikos P. and Sun, Xiaobai and Lu, Benzhuo},
  journal   = {Computer Physics Communications},
  volume    = {190},
  pages     = {173--181},
  year      = {2015},
  publisher = {Elsevier},
  doi       = {10.1016/j.cpc.2014.12.022}
}


```

## License

AFMPB is distributed under the **GNU General Public License v2 (or later)**; see `LICENSE.txt` for full terms and original author notices.
