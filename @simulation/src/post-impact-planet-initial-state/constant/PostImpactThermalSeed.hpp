#pragma once

#include <cstdint>

namespace derivean::simulation::postImpact {

// Reproducible world seed. It fixes the longitude of the idealized impact axis.
inline constexpr std::uint64_t referenceImpactThermalSeed = 42U;

// One contour interval in Stewart, Lock & Mukhopadhyay (2015), Figure 2.
// Use that interval as the full hemispheric contrast of this hot starting scenario.
inline constexpr double initialImpactHemisphericContrastKelvin = 500.0;

} // namespace derivean::simulation::postImpact
