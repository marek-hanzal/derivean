#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::postImpact {

struct PostImpactMeltCoolingReading {
    std::array<std::uint32_t, 2> regions;
    std::array<double, 2> massesKilograms;
    std::array<double, 2> enthalpiesJoules;
    double startAgeSeconds;
    double finishAgeSeconds;
    double durationSeconds;
    double netMassTowardSecondKilograms;
    double netEnthalpyTowardSecondJoules;
    double preparationWorkJoules;
    double compressionEnergyJoules;
    double kineticEnergyJoules;
    double unresolvedMechanicalEnergyJoules;
    double unresolvedMomentumTowardSecondKilogramMetersPerSecond;
    bool complete;
    std::size_t edgeIndex;
    std::array<double, 2> pressureAnomaliesPascals;
    std::array<double, 2> coverDisplacementsMeters;
    double coverGravitationalEnergyJoules;

    bool operator==(const PostImpactMeltCoolingReading&) const = default;
};

} // namespace derivean::simulation::postImpact
