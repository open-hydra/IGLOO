# Log & Timing

What IGLOO prints, and how to time a run.

## The startup log

Before it moves the parcels, IGLOO prints what it read. For a case with solidification:

```
  OpenMP threads =            5
  >> Output field: gas coupling source
  >> Field mollification OFF
  >> Background flow field => INPUT/solfile.tec
  >> constants of material 1 (A):
       T-melt               2.32700E+03  INPUT/phase.txt
       h-fus                1.07000E+06  INPUT/phase.txt
       cp-solid             6.00000E+02  INPUT/phase.txt
  >> [material 1] evap=0 liq=0 intf=0 boil=0 comb=0 solid=1 alpha-e= 1.000E+00
  >> [material 1] enthalpy datum relative (hOff =   0.0000E+00 J/kg)
     - Block   1 size =       60       5       5
```

Check it before a long run:

- **the constants**: each has the value you meant, from the file you meant (`input.ini` or the phase file);
- **the models of each material**: 0 is off (for `intf`, `VLE`; for `liq`, `ITC`; for `boil`, `clamp`);
- **the blocks**: their number and sizes are those of your mesh;
- **the warnings**: each line with `[WARNING]` names a value that was replaced or ignored.

With a connection, a chimera face or a 411/413 inlet, the setup also counts those faces
([Connections & Chimera](boundaries/connections.md), [Inlets](boundaries/inlets.md)).

## During and after a sweep

```
  Compute particles dynamics for material: A
     Group  1 => number of particles =     25
     >> ODE system (neq= 8):
        - solidification --> supercooling + recalescence (model 6)
        - constant particle mass and size
  Stop condition : All particles out of domain!
```

| Line | What to check |
|---|---|
| `Group ... number of particles` | the parcels of each group: too many are slow, too few are coarse ([Parcel Injection](configure/injection.md)) |
| `parcel(s) whose injection point no cell holds` | they were not integrated: the points are outside the mesh |
| `Inner loop >` | parcels that reached `max-inner-iter` ([Integrator & Tolerances](advanced/integrator.md)) |
| `block changes: ...` | the crossings between blocks ([Check the connections](boundaries/connections.md#check-the-connections)) |
| `wedge sector folds: N (multi-sector: M)` | M is 0, unless a parcel starts outside the wedge ([Axisymmetry](boundaries/symmetry-walls.md#axisymmetry-200)) |

## Time a run

```ini
[IGLOO-IO]
timers = on
```

After each write IGLOO prints a report. Part of one, from a small case on 5 threads:

```text
 [IGLOO-timing] sweep 0: 1 solve(s), 1 rank(s) x 5 thread(s) on rank 0
 [IGLOO-timing] phase setup:gas-read        0.221666 s  ranks min       0.221666 max       0.221666
 [IGLOO-timing] phase parcel-loop           0.180414 s  ranks min       0.180414 max       0.180414
 [IGLOO-timing] phase writeout+merge        0.136674 s  ranks min       0.136674 max       0.136674
 [IGLOO-timing] thread    0  parcels          1  busy       0.087614 s
 [IGLOO-timing] thread    1  parcels          2  busy       0.180334 s
 [IGLOO-timing] imbalance  rank parcel-loop max/mean    1.000
```

- **`phase`** lines say where the time goes: `parcel-loop` is the integration of the parcels.
- **`thread`** lines say how evenly the parcels are shared. Here thread 1 worked twice as long as thread 0.
- **`imbalance`** compares the ranks: 1 is a perfect balance.

Every line and phase, and the core-cycle counters: [Per-phase timers](../development/parallelization.md#per-phase-timers).
