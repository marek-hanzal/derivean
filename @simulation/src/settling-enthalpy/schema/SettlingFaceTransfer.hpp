#pragma once

namespace derivean::simulation::settlingEnthalpy {

struct SettlingFaceTransfer {
    double enclosedMassKilograms = 0.0;
    double inwardRateCubicMetersPerSecond = 0.0;
    double inwardVolumeCubicMeters = 0.0;
    double inwardEnthalpyJoules = 0.0;
};

} // namespace derivean::simulation::settlingEnthalpy
