# Theoretical Guide

The equations IGLOO solves and how it solves them. **Physics** describes a parcel of drops or particles, what it
exchanges with the gas, and the models of what happens to it: evaporation, solidification, combustion, breakup and the
erosion of the walls it hits. **Numerics** describes how a parcel is placed, followed through the mesh and integrated
in time, and how what it leaves behind becomes fields on the gas mesh.

<div class="grid cards" markdown>

-   :material-atom:{ .lg .middle } __Physics__

    ---

    The parcel and its equations, drag, heat and radiation, evaporation, solidification, combustion, breakup, wall
    erosion, and what the gas receives

    [:octicons-arrow-right-24: Physics](physics/index.md)

-   :material-grid:{ .lg .middle } __Numerics__

    ---

    The gas seen by a parcel, injection, time integration, cell tracking, and the fields deposited on the gas mesh

    [:octicons-arrow-right-24: Numerics](numerics/index.md)

</div>

The input that selects each model is in the User Guide, under [Physical Models](../user/configure/models.md); the
checks of each model are in [Verification & Validation](../vv/index.md).
