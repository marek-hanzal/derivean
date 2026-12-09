#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::postImpact {

struct PostImpactMeltCoolingReading {
    std::array<std::uint32_t, 2> regions;
    std::array<double, 2> massesKilograms;
    std::array<double, 2> enthalpiesJoules;
    double startAgeSeconds;
    double finishAgeSeconds;
    double netMassTowardSecondKilograms;
    double netEnthalpyTowardSecondJoules;
    double preparationWorkJoules;
    double compressionEnergyJoules;
    double kineticEnergyJoules;
    double unresolvedMechanicalEnergyJoules;
    double unresolvedMomentumTowardSecondKilogramMetersPerSecond;
    bool complete;

    bool operator==(const PostImpactMeltCoolingReading&) const = default;
};

} // namespace derivean::simulation::postImpact
