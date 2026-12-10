<p align="center">
  <h1 align="center">IGLOO</h1>
  <p align="center"><b>Integration of a General Lagrangian One-way ODE set</b></p>
</p>

<p align="center">
  <a href="https://open-hydra.github.io/IGLOO/"><img src="https://img.shields.io/badge/docs-online-brightgreen.svg" alt="Documentation"></a>
  <img src="https://img.shields.io/badge/language-Fortran-734f96.svg" alt="Language: Fortran">
  <a href="https://github.com/open-hydra/IGLOO/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-blue.svg" alt="License: GPLv3"></a>
</p>

---

IGLOO is an open-source Lagrangian solver for drops and particles, written in modern Fortran. It follows parcels of
particles through a *steady* gas on multi-block structured grids, and integrates each parcel's state (position,
velocity, temperature, and mass or number when they change) from its injection to its exit. The gas is read from a
Tecplot file, or given in memory by a coupled solver (the Hydra suite). Drag and heat exchange act on every parcel; evaporation,
solidification, combustion, breakup and wall erosion act when the material asks for them.

## Features

- **Drag and heat**: 13 drag laws (incompressible and compressible), six Nusselt correlations and grey-body
  radiation.
- **Evaporation**: d²-law, CEM, CEM-B, Abramzon–Sirignano and Tonini–Cossali, with an equilibrium or a
  Langmuir–Knudsen interface, Stefan blowing, a temperature profile inside the drop, and the boiling of a superheated
  drop.
- **Solidification**: undercooling, recalescence, the freezing plateau and melting, with breakup while the drop is
  liquid.
- **Metal combustion**: Beckstead's d^n law with an ignition gate, or the direct d² law; a drop may carry the oxide it
  forms, and leave it as a residue parcel at burnout.
- **Secondary breakup**: Pilch–Erdman, Reitz–Diwakar, Reitz KH-RT (with child parcels), TAB and ETAB.
- **Wall erosion**: Oka et al. and Neilson–Gilchrist laws, summed per wall cell.
- **Injection**: parcels on inlet faces (hexagonal packing on 3D faces) or at given points, with Dirac, Normal,
  LogNormal, Rosin–Rammler or tabulated size laws.
- **Fields for the gas**: the mass, momentum and energy the parcels exchange, and their averaged state, deposited on
  the gas mesh and smoothed by a conservative binomial mollifier, for a two-way coupling.
- **Adaptive time integration**: explicit DOPRI5 or stiff implicit SDIRK4, with cell tracking through conformal,
  periodic and chimera block connections and axisymmetric wedges.
- **Parallel execution**: OpenMP over the parcels, and an optional hybrid MPI + OpenMP build whose output does not
  depend on the rank count.

## Quick Start

### Prerequisites

| Requirement | Details |
|---|---|
| **CMake** | ≥ 3.23 |
| **Fortran compiler** | GNU (`gfortran`) or Intel/oneAPI (`ifort` / `ifx`) |
| **C/C++ compiler** | Required only for optional TecIO support |
| **Python 3** (tests) | the standard library (the suite runs on 3.6); scipy for the three boiling checks; matplotlib + numpy for the V&V figures |
| **git** (tests) | lists the files the history census reads; the census is skipped outside a git checkout |

### Build

```bash
git clone https://github.com/open-hydra/IGLOO.git
cd IGLOO                         # install.sh build fetches FiNeR's submodule, the configure ORION's and OSLO's releases

# Standalone build with GNU compilers and OpenMP
./install.sh build --compilers=gnu --use-openmp

# — or with Intel compilers and Tecplot binary I/O —
./install.sh build --compilers=intel --use-openmp --use-tecio

# As a Hydra submodule (reuses $HYDRADIR's dependency tree)
./install.sh build --compilers=intel --use-openmp \
  --include-orion=$HYDRADIR/lib/ORION \
  --include-oslo=$HYDRADIR/lib/OSLO \
  --include-finer=$HYDRADIR/lib/third_party/FiNeR

# Hybrid MPI + OpenMP (combines with --use-tecio)
./install.sh build --compilers=intel --use-openmp --use-mpi
```

The executable is placed in `bin/IGLOO`. `./install.sh compile` performs an incremental rebuild from the existing
CMake preset.

See the [Installation Guide](https://open-hydra.github.io/IGLOO/getting-started/installation/) for all build options
and troubleshooting.

### Run the test suite

```bash
./tests/test.sh all
```

`tests/` is one tree per model family; each holds oracle-checked end-to-end cases and literature-grounded model
tests, all registered in ctest. See the [Quick Start](https://open-hydra.github.io/IGLOO/getting-started/quick-start/)
for a full walkthrough.

## Dependencies

A standalone build takes FiNeR as a Git submodule, and ORION (2.2 or a later 2.x) and OSLO (1.1.1 or a later 1.x) as
the releases the configure checks out in `lib/` and records in `deps.lock`. The `--include-*` options share them with
the Hydra suite.

| Library | Role |
|---|---|
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O (Tecplot ASCII/binary) |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE solver library (DOPRI5, SDIRK4) |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser |

Optional external libraries: **OpenMP**, **MPI**, **TecIO** (pulled in transitively by ORION).

## Project Structure

```
IGLOO/
├── src/
│   ├── app/            # IGLOO executable (driver) + DocGen
│   └── lib/            # Solver library (IGLOOL)
├── lib/                # Dependencies of a standalone build: FiNeR's submodule, ORION's and OSLO's releases
├── tests/              # Verification & validation suite (ctest)
│   ├── standard/       # Drag and heat
│   ├── evaporation/    # Evaporation models, interface, blowing, conduction inside the drop, boiling
│   ├── solidification/ # Freezing and melting
│   ├── combustion/     # Beckstead and direct laws, carried oxide, residue
│   ├── breakup/        # TAB, ETAB, Pilch–Erdman, Reitz–Diwakar, Reitz KH-RT
│   ├── erosion/        # Erosion laws and wall sums
│   ├── coupling/       # Exchange functions for a coupled solver
│   ├── infrastructure/ # Gas reconstruction, input pipeline, injection, boundaries, refusals
│   ├── repeatability/  # Two-sweep state-leak gates
│   └── mpi/            # Rank-count gates (USE_MPI builds)
├── docs/               # Documentation source (Zensical, mkdocs.yml)
├── install.sh          # Build helper script
└── CMakeLists.txt
```

## Documentation

Full documentation is available at **[open-hydra.github.io/IGLOO](https://open-hydra.github.io/IGLOO/)**:

- Getting started: installation and a first case
- User guide: preparing, configuring and running a case, and the input reference
- Theoretical guide: the physics of a parcel, and the numerics that place, follow and integrate it
- Verification & validation: every model against its closed form or its source
- Developer guide: code structure, coupling, testing and versioning

## Citing IGLOO

If you use IGLOO in your research, please cite it as described in [CITATION.cff](CITATION.cff).

## License

IGLOO is free and open-source software released under the [GNU General Public License v3.0](LICENSE).
