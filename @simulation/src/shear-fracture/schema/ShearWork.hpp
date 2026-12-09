#pragma once

namespace derivean::simulation::shearFracture {

struct ShearWork {
    double drivingWorkJoulesPerMeter = 0.0;
    double confinementWorkJoulesPerMeter = 0.0;
    double elasticEnergyJoulesPerMeter = 0.0;
    double fractureWorkJoulesPerMeter = 0.0;
    double frictionHeatJoulesPerMeter = 0.0;
    double releasedMechanicalEnergyJoulesPerMeter = 0.0;

    bool operator==(const ShearWork&) const = default;
};

} // namespace derivean::simulation::shearFracture
