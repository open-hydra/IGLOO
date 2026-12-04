---
title: User Guide
---

# User Guide

This guide follows the order in which you work: prepare a case, configure it, run it, and tune it. Each step has its
own section in the sidebar.

<div class="grid cards" markdown>

-   :material-folder-open-outline:{ .lg .middle } __1. Prepare a Case__

    ---

    The materials, the gas field and the boundary conditions, in `INPUT/`

    [:octicons-arrow-right-24: The case directory](case-directory.md)

-   :material-cog-outline:{ .lg .middle } __2. Configure__

    ---

    `input.ini`: the parcels, the models and their constants, the numerics, the output

    [:octicons-arrow-right-24: Configure](configure/index.md)

-   :material-play:{ .lg .middle } __3. Run__

    ---

    Launch IGLOO, read its log, choose ranks and threads

    [:octicons-arrow-right-24: Run a case](run-a-case.md)

-   :material-tune:{ .lg .middle } __4. Advanced Setup__

    ---

    The integrator and its tolerances, parcels pressed onto a symmetry plane

    [:octicons-arrow-right-24: Advanced setup](advanced/index.md)

-   :material-format-list-bulleted:{ .lg .middle } __Reference__

    ---

    Every `input.ini` key, and the exact format of each file

    [:octicons-arrow-right-24: Parameter registry](reference/registry.md)

</div>

New to IGLOO? Start with [Getting Started](../getting-started/index.md), then follow the
[Quick Start](../getting-started/quick-start.md).

## I want to…

| I want to… | Go to |
|---|---|
| Know what a case directory holds, and how its files are named | [Case Directory](case-directory.md) |
| Describe the materials and their properties | [Phase & Material Data](phase.md) |
| Give IGLOO the gas, from a file or from hydra | [Gas Field & Coupling](gas-field.md) |
| Set up the boundaries | [Boundary Conditions](boundary-conditions.md) |
| Switch on a model or an option | [Configure](configure/index.md) |
| Choose where the parcels start, and how many there are | [Parcel Injection](configure/injection.md) |
| Give the materials, or groups of one substance, different models | [Physical Models](configure/models.md#models-of-each-material) |
| Know where a constant comes from | [Material Constants](configure/constants.md) |
| Choose the output, or the rows of a trajectory | [Output](configure/output.md) |
| Run a prepared case | [Run a Case](run-a-case.md) |
| Use MPI and OpenMP | [Parallel Execution](parallel.md) |
| Check the log, or time a run | [Log & Timing](log.md) |
| Choose the integrator and its tolerances | [Integrator & Tolerances](advanced/integrator.md) |
| Read a column of an output file | [Output Files](reference/output-files.md) |

## Reference

Exact formats and values, for looking things up:

- [Parameter Registry](reference/registry.md): every key, its default and its allowed values, generated from
  the code.
- [Boundary-Condition Records](reference/boundary-conditions.md)
- [Size-Distribution Files](reference/size-distribution.md)
- [Connected Faces & Ghost Nodes](reference/connected-faces.md)
- [Phase & Property Files](reference/phase-format.md)
- [Output Files](reference/output-files.md)
