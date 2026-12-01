# atlas-line

**What it gates.** A material line as ATLAS GPB writes it: every constant, in its order, 0 where it is not given. This
case is `evaporation/tc-box` with its constants on the line of `INPUT/phase.txt` instead of `input.ini`, which keeps
the only one that is 0 (`vapour-mass-fraction`: 0 on the line is "not given"). The line also holds the constants of
every model the case does not run: burning, what a drop carries, solidification and breakup. `check.py` runs tc-box's
own `input.ini` as a sibling into `ref-ini/` and requires identical outputs: every value of `source.tec`, and
`trajectories-A.dat`, `outloc-A.dat` and `scatter-A.dat` as sorted multisets. It also requires a non-zero mass
source, so that two runs evaporating nothing cannot pass.

**Oracle.** The sibling run of the same case with its constants in `input.ini`.

**RED.** A reader that takes 0 on the line as a value stops at setup or evaporates with another boiling point. A
reader that gives the material the constants of a model it does not run: `share=0.2` alone selects ODE model 8
(`determineModel`), for a drop that only evaporates.
