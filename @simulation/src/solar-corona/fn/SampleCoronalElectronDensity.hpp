#pragma once

#include "solar-corona/schema/SolarCoronaState.hpp"

#include <optional>

namespace derivean::simulation::astronomy {

// Displacement from the Sun center, in planet-fixed meters. Empty means the
// selected profile has no supported value at this epoch or radius.
[[nodiscard]] std::optional<double> sampleCoronalElectronsPerCubicMeter(const SolarCoronaState& corona,
    const math::Vector3Double& sunCenteredDisplacementMeters) noexcept;

} // namespace derivean::simulation::astronomy
