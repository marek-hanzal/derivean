#pragma once

#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-interface/schema/SettlingInterfaceCoolingState.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::settlingInterface {

// Two layers of one droplet diameter each surround the single active face.
[[nodiscard]] std::optional<SettlingInterfaceCoolingState> evaluateSettlingInterfaceCooling(
    settlingEnthalpy::CoupledSettlingConfiguration configuration, double elapsedSeconds,
    double conductivityWattsPerMeterKelvin, double emissivity, std::uint32_t timeSamplesPerDoubling = 32U
);

} // namespace derivean::simulation::settlingInterface
