# Size-Distribution Files

Column 8 of an [inlet record](boundary-conditions.md#inlet-columns) names a size law or a file. This
page describes the file.

## Which file IGLOO reads

A column-8 token that is not a law name names a file, whatever its shape (`psd`, `size-dist.txt`,
`INPUT/psd.dat`): IGLOO looks for it as written, relative to the case directory (the working directory
of a run), then as `INPUT/` + its file name. A token found under neither name is refused — `IGLOO:
size-distribution file not found` when it holds a `.` or a `/`, `IGLOO: unsupported distribution law`
otherwise (a misspelt law name such as `lognorml`). Keep the table in `INPUT/` and write
`distribution = INPUT/<file>` in ATLAS's inlet section: ATLAS (run in the case directory) and IGLOO
then read the same file.

## What the file holds

The file is plain text: blank lines and lines starting with `#`, `!` or `;` are skipped, and every other
line holds exactly two numbers, the particle **radius** $r_k$ [m] and its **mass fraction** $m_k$ (any
scale: IGLOO divides by $\sum m_k$). The radii must be positive and increase strictly, the fractions be
non-negative with a positive sum. The table is a histogram: class $k$ holds its mass uniformly between
the mid-points to its neighbours, the first and last classes extended by half the adjacent spacing (the
first edge floored at $r_1/2$), so the cumulative mass fraction is piecewise linear through the class
edges, and one draw $u$ of the random stream gives the diameter $d = 2r$ with $F(r) = u$. A single data
row is a Dirac at $2r_1$ and draws nothing. The file replaces columns 6 and 7 of the inlet; when column 6
holds a radius outside the table, IGLOO prints one notice. Each distinct path is read once.

```
# particle radius [m]   mass fraction
2.5e-6    0.05
4.0e-6    0.10
1.5e-5    0.35
3.0e-5    0.10
```

## What stops the run

Refused at setup, each with an `error stop` naming the defect: the file found under neither name, a data
line that is not two finite numbers, a radius ≤ 0, radii that do not increase, a negative fraction,
fractions summing to 0, no data rows. A size distribution applies to IGLOO's phase only: ICE reads the
first six inlet columns and is monodisperse per family.
