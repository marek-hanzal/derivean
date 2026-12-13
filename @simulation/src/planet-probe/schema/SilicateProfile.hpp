#pragma once

#include "magma/schema/SilicateReading.hpp"

#include "magma/schema/SilicateViscosity.hpp"
#include "magma/schema/SilicateVolume.hpp"
#include <optional>

namespace derivean::simulation::planet {

struct SilicateProfile {
    magma::SilicateReading phase;
    double samplePressurePascals;
    double shellDensityKilogramsPerCubicMeter;
    std::optional<double> storedDensityKilogramsPerCubicMeter{};
    std::optional<magma::SilicateVolume> dryVolume{};
    std::optional<magma::SilicateViscosity> viscosity{};
    bool fixedCrystalAssemblage{};
    bool extrapolatedLiquidPressure{};
    double pressurePascals{};
    double soundSpeedMetersPerSecond{};
};

} // namespace derivean::simulation::planet
