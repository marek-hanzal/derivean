#pragma once

#include "magma/schema/SilicateReading.hpp"
#include "pyrolite/schema/LiquidState.hpp"
#include "rheology/schema/SilicateResponse.hpp"

#include <optional>

namespace derivean::simulation::planet {

struct SilicateProfile {
    magma::SilicateReading phase;
    double samplePressurePascals;
    double shellDensityKilogramsPerCubicMeter;
    std::optional<double> storedDensityKilogramsPerCubicMeter{};
    std::optional<pyrolite::LiquidState> homogeneousLiquid{};
    rheology::SilicateResponse response{};
};

} // namespace derivean::simulation::planet
