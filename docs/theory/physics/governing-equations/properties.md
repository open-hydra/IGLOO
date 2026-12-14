# Property Tables

The heat capacity, density and enthalpy of a material are tables in temperature, linear between the integer kelvins
$T_i$ ([Phase & Material Data](../../../user/phase.md#constants-and-tabulated-properties)). When the heat capacity varies, the state is the enthalpy and the
temperature is read back from it through the same table, continued beyond its ends by its first and last segments:

$$
h(T) = h_i + s_i\,(T - T_i), \qquad s_i = h_{i+1} - h_i, \qquad
i = \min\bigl(\max(\lfloor T \rfloor, T_\mathrm{min}),\, T_\mathrm{max} - 1\bigr).
$$

$T(h)$ inverts the same pieces, so a table may start at any temperature.
