#pragma once

namespace derivean::simulation::shearFracture {

struct ShearWork {
    double drivingWorkJoules = 0.0;
    double confinementWorkJoules = 0.0;
    double elasticEnergyJoules = 0.0;
    double gravitationalEnergyJoules = 0.0;
    double fractureWorkJoules = 0.0;
    double frictionHeatJoules = 0.0;
    double releasedMechanicalEnergyJoules = 0.0;

    bool operator==(const ShearWork&) const = default;
};

} // namespace derivean::simulation::shearFracture
