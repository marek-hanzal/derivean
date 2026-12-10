#pragma once

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactCoveredMeltReading {
    double elapsedSeconds;
    std::array<double, 2> massesKilograms;
    std::array<double, 2> enthalpiesJoules;
    double pressureDifferencePascals;
    double faceVelocityMetersPerSecond;
    double transferredMassKilograms;
    double transferredEnthalpyJoules;
    double compressionEnergyJoules;
    double kineticEnergyJoules;
    std::array<double, 2> pressureAnomaliesPascals{};
    std::array<double, 2> coverDisplacementsMeters{};
    double coverGravitationalEnergyJoules = 0.0;

    bool operator==(const PostImpactCoveredMeltReading&) const = default;
};

} // namespace derivean::simulation::postImpact
