#pragma once

namespace derivean::sim {

// Saturation capacity of aqueous fluid for carbonate carbon, in mol/kg H₂O
// (Lan et al. 2023, credits/planet.md). Finite positive conditions beyond
// the 0.5-5.0 GPa, 300-800 °C table hold its nearest boundary values.
double slabCarbonateMolPerKgWater(double pressurePa, double kelvin);

} // namespace derivean::sim
