#pragma once

#include "compressive-yield/schema/CompressiveYield.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Uniform horizontal minus vertical compression and connected area fraction in [0, 1].
// A positive thickness spans zero to at most 140 GPa of linearly increasing overburden.
// A zero gradient gives an unconfined section. With no contacts there is no solid plane.
[[nodiscard]] std::optional<CompressiveYield> compressiveYield(double compressionPascals, double connectedFraction,
                                                               double thicknessMeters,
                                                               double pressureGradientPascalsPerMeter) noexcept;

} // namespace derivean::simulation::planet
