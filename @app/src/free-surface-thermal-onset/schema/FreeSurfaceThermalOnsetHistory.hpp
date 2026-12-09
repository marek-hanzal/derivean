#pragma once

#include "free-surface-thermal-onset/schema/FreeSurfaceThermalFailure.hpp"

#include <optional>

namespace derivean::application::freeSurfaceThermalOnset {

struct FreeSurfaceThermalOnsetHistory {
    bool hasConnectedSkin = false;
    std::optional<FreeSurfaceThermalFailure> lowerStrengthFailure;
    std::optional<FreeSurfaceThermalFailure> upperStrengthFailure;
};

} // namespace derivean::application::freeSurfaceThermalOnset
