# Code Structure

---

## Library/executable split

`src/lib/` compiles to a static library `IGLOOL`; `src/app/IGLOO.f90` is an
short driver that links against it:

```fortran
program IGLOO
  use IGLOO_module,   only: obj_IGLOO
  use IGLOO_Mod_MPI,  only: mpi_init_env, mpi_finalize_env
  implicit none
  type(obj_IGLOO) :: IGLOOsolver

  call mpi_init_env()          ! no-op without USE_MPI
  call IGLOOsolver%setup()
  call IGLOOsolver%solve()
  call IGLOOsolver%writeout()
  call mpi_finalize_env()
end program IGLOO
```

All simulation state lives in the single `obj_IGLOO` instance.

---

## Top-level object: `obj_IGLOO`

Defined in `src/lib/obj_IGLOO.f90` (`module IGLOO_module`):

| Field | Type | Role |
|-------|------|------|
| `geoblock(:)` | `obj_block` | Geometry arrays (nodes, face normals, cell volumes) |
| `gasblock(:)` | `obj_flowblock` | Frozen gas field interpolated onto the mesh |
| `source(:)` | `obj_sourceblock` | Gas-coupling source terms (mass, momentum, energy) |
| `euler(:,:)` | `obj_eulerblock` | Equivalent Eulerian fields; 2-D: `(block, family)` |
| `material(:)` | `obj_material` | Per-material data; each `obj_material` owns a `group(:)` array of particle groups |
| `eulSwitch`, `srcSwitch` | `logical` | Enable Eulerian/source output paths |

Methods:

| Method | Purpose |
|--------|---------|
| `setup([external_gas])` | `setup_static` + `reset_state`: read config and gas field, pin particles at injection points |
| `setup_static([external_gas])` | Once per run: INI, mesh, BCs, particle pinning |
| `reset_state([external_gas])` | Once per sweep: restore the pinned population to its injection state and re-import the gas |
| `set_ghost_face(b, f, density, velocity, temperature, mil, kl, gam, R)` | Gas-order 2, between `reset_state` and `solve`: the parent's values at the ghost nodes of face `f` of block `b`, kept for that sweep in place of IGLOO's own fill |
| `set_output(write, tag)` | Before `solve`, in force until the next call: whether the sweeps write their files, and the tag of their names ([Which sweeps write](coupling.md#which-sweeps-write)) |
| `solve()` | OpenMP-parallel sweep of all particles |
| `writeout()` | Write Eulerian and source fields to `OUTPUT/` |
| `getSourceTerms(...)` | `pure` function; returns drag force and heat-transfer rate for given local state (used by hydra) |

What a parent exchanges with IGLOO (mass, momentum and energy to the gas; mass offered to the parcels; births)
goes through `IGLOO_Mod_Exchange` (`src/lib/coupling/`): [Coupling with other solvers](coupling.md).

---

## Hydra integration hook

`obj_IGLOO%setup` accepts an *optional* `external_gas` argument of
`type(orion_data)` (from the ORION library). When present, IGLOO copies the gas
field from memory via `copyORION` and skips reading a Tecplot file; `gas-file` in
`[IGLOO-IO]` is ignored.

A single-sweep embedder calls `setup` → `solve` → `writeout`; a parent with an evolving gas
field calls `setup_static` once and then `reset_state` → `solve` → `writeout` per sweep (see
[Embedding IGLOO](coupling.md#embedding-igloo)). IGLOO does not participate
in the gas time loop; each sweep integrates every particle over the frozen field.

---

## Hot path: `Lib_Integration.f90::integrate`

Called from `obj_IGLOO%solve` inside `!$OMP PARALLEL DO`. For each particle it:

1. Selects the ODE RHS function via `Lib_RHS.f90::determineModel(phaseChange, brkupEqOde)`
   (a material with `combustion = Beckstead` is routed to `rhsBurn` instead, or to `rhsBurnCarry` with
   `share > 0` or `carry=Gallier21`):

   | `phaseChange` | `brkupEqOde` | RHS |
   |:---:|:---:|-----|
   | `.false.` | `.false.` | `rhsStandard` |
   | `.true.`  | `.false.` | `rhsEvaporation` |
   | `.false.` | `.true.`  | `rhsBreakupOnly` |
   | `.true.`  | `.true.`  | `rhsEvapBreakup` |

2. Advances the ODE state via `oslo::Run_ODESolver`.
3. Tracks geometric cell crossings via `IGLOO_RayFaceIntersection3D` (ray/face
   intersection on hexahedral cells).
4. On KH-shed events, appends the child parcel to the parent's growable `shedList`
   (`gr%shed(ip)`). The outer `maxLoop` iteration in `solve` drains the lists into new
   particles and grows the particle array geometrically (2×) as needed.

---

## Module naming

Most modules carry the `IGLOO_` prefix: `IGLOO_module`, `IGLOO_particles`,
`IGLOO_data_block`, `IGLOO_IO`, `IGLOO_IO_INI`, `IGLOO_bcBox`, etc.

The integration core is deliberately unprefixed: `Lib_Integration`, `Lib_RHS`,
`Lib_Equations`.

---

## Shared runtime state: `IGLOO_variables`

`src/lib/variables.f90` declares all shared module-level variables: `nb`
(number of blocks), `nm` (number of materials), `eulerSwitch`, `phaseChange`,
`rtol`, `atol`, `ode_word`, tolerances, output unit numbers, body-acceleration
vector, mollification flags, and more. Populated once at startup by
`IGLOO_IO_INI::read_IGLOO_input` reading `input.ini`.

!!! warning "OpenMP and module-level state"
    Any module-level scratch used inside the OMP parallel region must be declared
    `!$omp threadprivate`. See [Contributing](contributing.md) for the rules.

---

## CMake layout

| Target | Links | Notes |
|--------|-------|-------|
| `IGLOOL` (static lib) | `FiNeR::FiNeR OSLO ORION` | `src/lib/*.f90` + `src/lib/config/*.f90` |
| `IGLOO` (exe) | `IGLOOL FiNeR::FiNeR` (+ `-pthread` when `USE_TECIO=ON`) | `src/app/IGLOO.f90` |
| `DocGen` (exe) | `IGLOOL` | `src/app/docgen.f90`; standalone builds only (see below) |

---

## Two build modes

| Mode | Dependency source | Switch |
|------|-------------------|--------|
| Standalone | `lib/ORION` and `lib/OSLO`, the releases of `deps.lock` checked out by the configure; the submodule `lib/FiNeR` (see [Versioning](versioning.md)) | default |
| Submodule of hydra | `$HYDRADIR/lib/{ORION,OSLO,third_party/FiNeR}` | `--include-orion=`, `--include-oslo=`, `--include-finer=` |

When IGLOO is configured *by* hydra, only `src/lib/CMakeLists.txt` runs — the
top-level `if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)` block is
skipped and `src/app/CMakeLists.txt` (which adds the `DocGen` target) is not
included. DocGen is therefore a **standalone-only** tool.

!!! warning "`compile` keeps the dependency paths of the last `build`"
    `./install.sh build` records the paths given in `CMakePresets.json`, and
    `compile` reuses them. Always run `build`, not `compile`, when changing a
    dependency path.

---

## DocGen

`src/app/docgen.f90` is a standalone executable: it calls
`src/lib/config/Register_IGLOO.f90::Register_IGLOO_Params()` and then
`reg%generate_markdown(...)` to write `docs/user/reference/registry.md`.

The registry in `src/lib/config/Register_IGLOO.f90` **must be kept in sync**
with the runtime reader `src/lib/Lib_INI.f90`. When adding or changing an
`input.ini` key, update both files (at setup the registry is also the list of the keys that
the first four sections accept); see [Contributing](contributing.md).
