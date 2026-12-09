#pragma once

namespace derivean::simulation::verticalDrop {

struct VerticalDropReading {
    double clearanceMeters;
    double downwardSpeedMetersPerSecond;
    double impactHeatJoules;
    double groundImpulseNewtonSeconds;
    bool landed;
};

} // namespace derivean::simulation::verticalDrop
