#pragma once

#include "solar-corona/schema/SolarCoronaState.hpp"

#include <optional>

namespace derivean::simulation::astronomy {

// Samples the analytic Saito profile at a Sun-centered displacement in planet-fixed meters.
// Other density sources and unsupported radii yield an empty result.
[[nodiscard]] std::optional<double> sampleCoronalElectronsPerCubicMeter(
    const SolarCoronaState& corona, const math::Vector3Double& sunCenteredDisplacementMeters) noexcept;

} // namespace derivean::simulation::astronomy
