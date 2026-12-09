#pragma once

#include <optional>

namespace derivean::simulation::shearFracture {

struct ShearFractureReading {
    std::optional<double> fractureAgeSeconds;
    double slipMeters = 0.0;
    double elasticShearStressPascals = 0.0;
    double elasticEnergyJoulesPerSquareMeter = 0.0;
    double fractureWorkJoulesPerSquareMeter = 0.0;
    double frictionHeatJoulesPerSquareMeter = 0.0;
    double releasedMechanicalEnergyJoulesPerSquareMeter = 0.0;

    bool operator==(const ShearFractureReading&) const = default;
};

} // namespace derivean::simulation::shearFracture
