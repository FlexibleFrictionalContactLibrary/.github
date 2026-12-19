<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="logo-dark.svg">
    <img src="logo.svg" alt="ffclib — flexible frictional contact library" width="320">
  </picture>
</p>

**ffclib** is an open format, a C++ library and a collection of discrete 3D **frictional contact problems with
compliant bilateral constraints**. It extends [fclib](https://github.com/FrictionalContactLibrary/fclib)'s global
problem by a compliance matrix `C`, so that one problem file holds a complete time step of a multibody or finite
element system: rigid bodies, joints, elastic rods and meshes, and frictional contacts.

```
M v = f + H r + G λ                    balance of momentum
Gᵀ v + b + C λ = 0                     bilateral rows; C = 0: perfect constraints (plain fclib)
u = Hᵀ v + w                           contact velocities
K*_μc ∋ û_c ⊥ r_c ∈ K_μc               Coulomb's law at each contact c
```

The unknowns are the velocities `v`, the contact percussions `r` and the bilateral percussions `λ`. Every ffclib file
is also an fclib file, and ffclib reads plain fclib files.

## Repositories

| | |
|---|---|
| [**ffclib**](https://github.com/FlexibleFrictionalContactLibrary/ffclib) | The C++17 library: reading and writing problems (fclib's HDF5 layout plus `/fclib_global/C`), error measures of a candidate solution (balance, bilateral rows, Coulomb's and the convexified contact law), and solvers: Schur-complement Gauss–Seidel (bilateral rows eliminated exactly, Nesterov acceleration, parallel sweeps with OpenMP, a CUDA version), projected Gauss–Seidel/SOR, and the conic solvers Clarabel, SCS, QOCO and ConicXX for the convexified law. Apache-2.0. |
| [**ffclib-library**](https://github.com/FlexibleFrictionalContactLibrary/ffclib-library) | The problems: 14 families of 50 time steps each, from about 100 to 670,000 velocities and up to 216,000 contacts, with the producer's solution and warm start. Files in Git LFS, one folder per family with a manifest of sizes and solver statistics. Apache-2.0. |

<p align="center">
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/domino/domino_hardest.png" alt="domino" title="domino">
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/slinky/slinky_hardest.png" alt="slinky" title="slinky">
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/net_wires/net_wires_hardest.png" alt="net_wires" title="net_wires"><br/>
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/cardhouse/cardhouse_hardest.png" alt="cardhouse" title="cardhouse">
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/strandbeest/strandbeest_hardest.png" alt="strandbeest" title="strandbeest">
  <img height="150px" src="https://raw.githubusercontent.com/FlexibleFrictionalContactLibrary/ffclib-library/main/Global/CardilloCxx/chain_fountain/chain_fountain_hardest.png" alt="chain_fountain" title="chain_fountain">
</p>

## Problems

All families come from [CardilloCxx](https://github.com/CardilloCxx/CardilloCxx), a nonsmooth multibody engine with
Moreau-θ time stepping. Each family is a simulation run, and its 50 files are the 50 steps with the most solver
iterations.

| kind | families |
|---|---|
| rigid bodies | `cardhouse`, `chute`, `domino`, `domino_cube`, `leaning_tower`, `stacked_spheres` |
| rigid bodies with joints | `chain_fountain` |
| elastic rods and links (compliant bilateral rows) | `cilia_walker`, `net_detailed`, `net_wires`, `printer3d`, `rubber_band`, `slinky`, `strandbeest` |

ffclib-library's README lists every family with its sizes, time step and stored solution.

## Quick start

```bash
# the library and its example program ffclib_solve
git clone https://github.com/FlexibleFrictionalContactLibrary/ffclib.git
cmake -S ffclib -B ffclib/build
cmake --build ffclib/build -j

# one family of problems (the whole collection is about 7 GB)
git lfs install
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/FlexibleFrictionalContactLibrary/ffclib-library.git
git -C ffclib-library lfs pull --include "Global/CardilloCxx/slinky/*"

# read a problem, print the errors of the stored solution, solve it again
ffclib/build/ffclib_solve ffclib-library/Global/CardilloCxx/slinky/slinky_000027.hdf5
```

In C++:

```cpp
#include <ffclib/io.hpp>
#include <ffclib/solver/schur_gauss_seidel.hpp>

const ffclib::Record rec = ffclib::read("slinky_000027.hdf5");
const ffclib::Result res = ffclib::schurGaussSeidel(rec.problem, ffclib::SchurGaussSeidelSettings{});
// res.solution (v, r, lambda), res.converged, res.iterations, res.errors
```

ffclib's README covers the format, the error measures, the solvers and their options, the build options (conic
solvers, OpenMP, CUDA, METIS) and the use from CMake.

## Relation to fclib

ffclib builds on [fclib](https://github.com/FrictionalContactLibrary/fclib) and its collection
[fclib-library](https://github.com/FrictionalContactLibrary/fclib-library): the same global problem, the same HDF5
layout, the same split into a library and a problem collection. It adds what fclib's global problem cannot express:
compliant bilateral rows, which describe elastic rods and soft joints within one time step.
