#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureCoolingState.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureCooling {

// The sample starts fully molten and the reference temperature is fully solid.
// Heat extraction stops when the sample reaches the specified reference temperature.
[[nodiscard]] std::optional<MixtureCoolingState> evaluateMixtureCooling(
    std::span<const MixtureConstituent> constituents,
    double initialTemperatureKelvin,
    double referenceTemperatureKelvin,
    double requestedHeatRemovalJoules
);

} // namespace derivean::simulation::mixtureCooling
