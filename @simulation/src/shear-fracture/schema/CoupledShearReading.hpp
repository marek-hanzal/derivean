#pragma once

#include "shear-fracture/schema/ShearBandReading.hpp"

#include <array>

namespace derivean::simulation::shearFracture {

struct CoupledShearReading {
    std::array<ShearBandReading, 2> bands{};
    bool attached = false;
    double imposedOffsetMeters = 0.0;
    double elasticEnergyJoulesPerSquareMeter = 0.0;
    double drivingWorkJoulesPerSquareMeter = 0.0;
    double fractureWorkJoulesPerSquareMeter = 0.0;
    double frictionHeatJoulesPerSquareMeter = 0.0;
    double releasedMechanicalEnergyJoulesPerSquareMeter = 0.0;
    double deeperStressChangeAtShallowFracturePascals = 0.0;

    bool operator==(const CoupledShearReading&) const = default;
};

} // namespace derivean::simulation::shearFracture
