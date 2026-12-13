#pragma once

#include "magma-source/schema/MagmaSource.hpp"
#include "silicate-strength/schema/SilicateStrength.hpp"

namespace derivean::simulation::planet {

struct MagmaFeed {
    MagmaSource source;
    SilicateStrength host;
    double hostTemperatureKelvin{};
    double pressurePascals{};
    double densityKilogramsPerCubicMeter{};
    double hostDensityKilogramsPerCubicMeter{};
    double gravityMetersPerSecondSquared{};
    double conductivityWattsPerMeterKelvin{};
    double upwellingKilograms{};
    double collectingAreaSquareMeters{};
    double seconds{};
};

} // namespace derivean::simulation::planet
