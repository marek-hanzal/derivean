#pragma once

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Cosmic microwave background equilibrium temperature (Fixsen 2009, ApJ 707, 916-920: 2.72548 +/- 0.00057 K).
// See docs/credits.md#planetary-thermal-evolution-v6.
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

inline constexpr std::uint32_t defaultMaximumAdaptiveSubsteps = 32U;
inline constexpr double defaultMaximumRelativeTemperatureChangePerSubstep = 0.15;
inline constexpr double defaultNewtonRelativeTolerance = 1.0e-11;
inline constexpr std::uint32_t defaultMaximumNewtonIterations = 64U;
inline constexpr double defaultConjugateGradientRelativeTolerance = 1.0e-13;
inline constexpr std::uint32_t defaultMaximumConjugateGradientIterations = 1024U;
inline constexpr double defaultEnergyBalanceRelativeTolerance = 1.0e-10;

} // namespace derivean::simulation::thermalEvolution
