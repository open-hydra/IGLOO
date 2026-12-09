# INFO — infrastructure/injection-records (`OUTPUT/injection-<mat>.dat`, e2e)

## Reference
No literature value: an output contract.

## Model
`OUTPUT/injection-<mat>.dat` (`[IGLOO-IO] out-injection`, on by default) holds one record per injected parcel, one
zone per injection group: `X Y Z U V W T d_p m_p mdot npdot ID`, the parcel's state as it enters the domain, before
its first step. A parcel that is not integrated, a breakup child and a burnout residue have none.

## Fixture
`erosion/wall-flux`'s `INPUT/` (symlinked) and deck without `[IGLOO-Erosion]`: five assigned NoDrag/NoHeat streams
(d = 11.89 µm, 600 K), `A 2`, `B 1` (ρ_A = 2950, ρ_B = 1000, `two-mat`'s table).

## Gates (`check.py`)
| Gate | Checks | Tolerance (measured) |
|---|---|---|
| I0 | normal end | — |
| I1 | the variables; one zone per group (A 2, B 1), five records each | — |
| I2 | every record = its stream's `[IGLOO-BC]` position, velocity, temperature, diameter, flow; m_p = π/6 ρ d³, npdot = mdot/m_p; ID = the stream's | 2e-6, the prints (2.2e-9) |
| I3 | `ref-off/` (`out-injection = off`): no injection file, the same exit records | exact |
