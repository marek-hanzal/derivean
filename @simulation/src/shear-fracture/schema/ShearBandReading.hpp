#pragma once

#include <optional>

namespace derivean::simulation::shearFracture {

struct ShearBandReading {
    std::optional<double> fractureAgeSeconds;
    double slipMeters = 0.0;
    double stressPascals = 0.0;
    double stressBeforeFracturePascals = 0.0;
    double availableFractureWorkJoulesPerMeter = 0.0;
    double requiredFractureWorkJoulesPerMeter = 0.0;

    bool operator==(const ShearBandReading&) const = default;
};

} // namespace derivean::simulation::shearFracture
