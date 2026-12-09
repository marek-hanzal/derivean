#pragma once

namespace derivean::simulation::crackBridgeTension {

// Doquet et al. (2015), Fig. 15 and section IV.B: borosilicate specimen vacuum-annealed at
// 400 °C for 240 h. Choose the lower end of the inferred tensile-strength range.
inline constexpr double annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter = 1.0e15;
inline constexpr double annealedGlassBridgeTensileStrengthPascals = 27.0e6;

} // namespace derivean::simulation::crackBridgeTension
