# Acknowledgements

---

## Authors

The contributors to IGLOO are listed in [`AUTHORS.md`](https://github.com/open-hydra/IGLOO/blob/main/AUTHORS.md),
and the authors to cite in [`CITATION.cff`](https://github.com/open-hydra/IGLOO/blob/main/CITATION.cff).

---

## Dependencies

IGLOO builds on three open-source libraries. A standalone build takes FiNeR as a Git submodule, and ORION and OSLO as
the releases its configure checks out; a Hydra build shares its own copies.

| Library | Role |
|---------|------|
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O (Tecplot ASCII/binary) |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE solver library (DOPRI5, H-SDIRK4) |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser |

Optional dependency: **TecIO** (Tecplot binary output), pulled in transitively by
ORION when `--use-tecio` is set.

Documentation is built with [Zensical](https://zensical.org) (MIT), by the team of Material for MkDocs. It reads
the configuration of MkDocs (`mkdocs.yml`), with which the documentation was first written.
