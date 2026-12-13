#pragma once

#include "magma/schema/SilicateReading.hpp"

#include <optional>

namespace derivean::simulation::planet {

struct SilicateProfile {
    magma::SilicateReading phase;
    double samplePressurePascals;
    double shellDensityKilogramsPerCubicMeter;
    std::optional<double> storedDensityKilogramsPerCubicMeter{};
    std::optional<double> dryDensityKilogramsPerCubicMeter{};
    bool fixedCrystalAssemblage{};
    bool extrapolatedLiquidPressure{};
};

} // namespace derivean::simulation::planet
