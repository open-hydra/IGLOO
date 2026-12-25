# block-pin (`mpi-block-pin`)

Under an owner map the pinning stays replicated: every rank pins every block's parcels, the pin-time draws in one
stream over all blocks, from the inflow-cell gas flow that each block's owner broadcasts (`shareInflowGas`,
`src/lib/obj_IGLOO.f90`; the gas of a block another rank owns is zero on import). `blocksweep --dump-pin` writes, per
rank, every group's `nInjected` and `lastID` and every pinned parcel's ID, `iInj`, `pInj`, `vInj`, `dInj`, `tpInj`,
`mdotInj` and `rngState` (reals as hex words). Each deck runs at 1 rank without a map and at 2 ranks × 1 thread with
its map; every rank's 2-rank dump must equal the 1-rank dump line for line.

| deck | built from | map |
|---|---|---|
| `consistency-psd` | `mpi/consistency-psd` (`psd-table`: one block, 20 000 parcels drawn from a tabulated law) | `1` |
| `inlet403` | `make_box_case.py --blocks 2 --inlet-code 403`, `standard/drag-stokes`'s `input.ini` | `0,1` |
| `pin-401-mdotmax` | `make_box_case.py --blocks 2`, the same `input.ini` with `[IGLOO-Numerics] mdot-max = 0.25` g/s | `0,1` |

On `consistency-psd` rank 0 owns no block: it pins the one block from the gas flow rank 1 broadcasts, and its dump
must still be the one-rank dump.

`pin-401-mdotmax`: an inlet cell carries krho' × ṁ_gas = (0.34 / 0.66) × 1.2 kg/m³ × 10 m/s × 10⁻⁴ m² = 0.618 g/s
(from the generator's constants), so `NpMin` = ⌈0.618 / 0.25⌉ = 3 and each cell's pin count follows its ṁ_gas. A
rank that pinned block 1 from the zero gas it imports would pin one parcel per cell. On the other two decks
(`mdot-max` absent) the pin count does not read ṁ_gas: they guard the replicated stream and the 403 payload, not the
broadcast.

`check.py`: P1 every run exits 0, the 2-rank runs print `MPI ranks = 2`; P2 every rank's dump equals the 1-rank dump;
P3 `pin-401-mdotmax` pins at least two parcels in every inlet cell (the deck exercises the `mdot-max` branch); P4
the generator's block-mode decks set up at one rank (`--blocks 3`, `--blocks 4`, `--periodic-x`, a 4-block 403 inlet).

RED: the broadcast of the inflow gas skipped (`shareInflowGas`): P2 on `pin-401-mdotmax`, rank 1's dump differs from
line 1.
