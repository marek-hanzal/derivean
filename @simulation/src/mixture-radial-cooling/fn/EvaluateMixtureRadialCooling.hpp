#pragma once

#include "mixture-radial-cooling/schema/MixtureRadialCoolingState.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/SettlingRegion.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::mixtureRadialCooling {

// The source is a contiguous center-to-surface snapshot, with masses fixed throughout cooling.
[[nodiscard]] std::optional<MixtureRadialCoolingState> evaluateMixtureRadialCooling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration, const settlingEnthalpy::SettlingRegion& source,
    double elapsedSeconds, double conductivityWattsPerMeterKelvin, double emissivity, std::uint32_t samplesPerDoubling = 16U
);

} // namespace derivean::simulation::mixtureRadialCooling
