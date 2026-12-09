#pragma once

namespace derivean::simulation::shearBondFracture {

struct ShearBondLoading {
    double appliedWorkJoules = 0.0;
    double elasticEnergyJoules = 0.0;
    double fractureWorkJoules = 0.0;
};

} // namespace derivean::simulation::shearBondFracture
