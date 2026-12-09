#pragma once

namespace derivean::simulation::elasticShear {

struct SimpleShearResponse {
    double shearStressPascals;
    double shearStrain;
    double lateralDisplacementMeters;
    double elasticEnergyJoules;
};

} // namespace derivean::simulation::elasticShear
