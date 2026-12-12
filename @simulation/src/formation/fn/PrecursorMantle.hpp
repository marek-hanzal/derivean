#pragma once

#include "formation/schema/MantleIntegral.hpp"

#include <optional>

namespace derivean::simulation::formation {

[[nodiscard]] std::optional<MantleIntegral> integratePrecursorMantle(double massKilograms, double silicateMassKilograms,
                                                                     double radiusMeters,
                                                                     double entropyJoulesPerKilogramKelvin) noexcept;

} // namespace derivean::simulation::formation
