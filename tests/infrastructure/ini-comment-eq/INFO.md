# INFO — infrastructure/ini-comment-eq (`=` inside an in-section `;` comment, e2e)

## Reference
Not a physics case: no literature reference, no oracle curve. The physics is
`standard/drag-stokes`' (uniform gas box, Stokes drag) and is gated there. This case
gates the **INI parser contract** only.

## What it pins
A FiNeR without the inline-comment stripping of upstream PR #33 ("patch_inline_comments")
treats a `;` comment line that contains an `=` as an option: `finer_option_t` returns
`ERR_OPTION`, `parse_options` exits its loop, and **every option after that line in the
same section is dropped** — later sections still parse. The solver then runs on the
defaults for the dropped keys and prints `ERROR: parse "..." failed!` to stderr **at exit
0** (`Lib_INI.f90` passes no `error=`). Nothing else in the suite sees this: no other
fixture has an `=` inside an in-section comment, and such a run still produces a full,
plausible trajectory set. A standalone build and a build inside hydra parse the **same
`input.ini` identically** only while their FiNeR copies agree on inline comments.

## Fixture
`INPUT/` symlinks `standard/drag-stokes/INPUT` whole. `input.ini` is drag-stokes' own
file with **one line added** in `[IGLOO-IO]`, after `gas-file`, and the same line first in `[IGLOO-Numerics]`:

    ; the injected size is d = 2 rp = 11.89 um, kv = 0.1 (an equals sign inside a comment line)

Keys that follow them — `print-dcell` and `out-file`, `gas-order` — are the oracle:
each is read by a FiNeR that strips inline comments and dropped by one that does not.

⚠ drag-stokes' **preamble** is kept verbatim, seven `=`-bearing `;` lines included. Those
precede the first `[`, so they sit outside every section and are inert under **both**
parsers. The trap is in-section only — do not "lint" the preamble, and do not remove the
added lines' `=`: they are the entire fixture.

## What it verifies

| gate | assertion | reads |
|---|---|---|
| a | no parse error on stderr | `run_err.txt` free of `parse` / `failed!` |
| b | `gas-order = 1` was read | `Defaulting to 2nd order` **not** printed |
| c1 | `out-file = S` was read (**positive** witness) | ` >> Output field: gas coupling source` printed, `equivalent eulerian` not |
| c2 | the S output set, and only it | `OUTPUT/source.tec` present, `OUTPUT/euler1.tec` absent |
| d | the run is otherwise intact | `OUTPUT/outloc-A.dat` holds 25 data rows |

c1 is deliberately a **positive** witness. An absence-only oracle ("`Defaulting to 2nd
order` was not printed") passes on a run that never read the file at all — the house
failure mode. `Lib_INI.f90` prints that line for `out-file = S` and a different one
(`Output fields: gas coupling source & equivalent eulerian`) for the `E+S` default, so
the two states are distinguishable by presence, not by absence.

## RED signature (a FiNeR without inline-comment stripping)
Measured on a release build against FiNeR v2.0.4: `rc = 0`, and the solver reports
nothing wrong on stdout.

| gate | result without the stripping |
|---|---|
| a | **FAIL** — stderr: `ERROR: parse "; the injected size is d = 2 rp = 11.89 um, kv = 0.1 (an equals sign inside a comment line)" failed!` |
| b | **FAIL** — ` >> Defaulting to 2nd order rebuilding of the gas phase` |
| c1 | **FAIL** — ` >> Output fields: gas coupling source & equivalent eulerian` (the `E+S` default) |
| c2 | **FAIL** — `OUTPUT/euler1.tec` written |
| d | PASS — 25 rows either way (the gas is spatially uniform, so ord1 and ord2 reconstruct the same field) |

GREEN with the stripping: `strip_inline_comment` (`src/lib/finer_section_t.f90`) blanks
the comment before the `=` test in `parse_options` and `sanitize_source`; stderr empty, 5/5
PASS.

## Pass criterion
All five gates PASS. No tolerances: every assertion is a string presence, a file
existence or an exact integer count.

## Note on the checkout this gate depends on
FiNeR does not track its own five dependencies (`src/third_party/.gitignore` is `*`) while
`FiNeR/CMakeLists.txt` still `add_subdirectory`s them, so a bare FiNeR checkout cannot
configure. IGLOO's `CMakeLists.txt` clones them at pinned commits at configure time
(`ensure_finer_dependencies`); hydra's build fills them for its own FiNeR. Parity between a
standalone build and a build inside hydra is **parser-level** (`finer_section_t.f90` is
identical in the two FiNeR copies), which is what this gate asserts.
