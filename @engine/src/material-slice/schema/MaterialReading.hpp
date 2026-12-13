#pragma once

#include "silicate-thermal/schema/SilicateThermalState.hpp"
#include "world-material/schema/MaterialIdentity.hpp"
#include "world-material/schema/MaterialState.hpp"

#include <optional>

namespace derivean::engine {

// One point along a surface cell's centre ray. Only a single constituent has a unique identity.
struct MaterialReading {
    world::MaterialState state = world::MaterialState::Unavailable;
    std::optional<world::MaterialIdentity> identity{};
    std::optional<double> densityKilogramsPerCubicMeter{};
    std::optional<double> specificInternalEnergyJoulesPerKilogram{};
    std::optional<double> specificEnergyDeviationJoulesPerKilogram{};
    std::optional<simulation::planet::SilicateThermalState> silicate{};
};

} // namespace derivean::engine
