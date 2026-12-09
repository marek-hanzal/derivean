#pragma once

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactMeltTransfer {
    double elapsedSeconds;
    double periodSeconds;
    std::array<double, 2> surfaceOffsetsMeters;
    std::array<double, 2> liquidMassesKilograms;
    std::array<double, 2> liquidEnthalpiesJoules;
    double transferredMassKilograms;
    double pressureDropPascals;
    double faceForceNewtons;
    double faceVelocityMetersPerSecond;
    double faceMomentumKilogramMetersPerSecond;
    double pressureImpulseNewtonSeconds;
    double gravitationalEnergyJoules;
    double kineticEnergyJoules;
    double initialGravitationalEnergyJoules;
};

} // namespace derivean::simulation::postImpact
