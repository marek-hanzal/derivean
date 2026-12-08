#pragma once

namespace derivean::simulation::elastoplasticShear {

struct ElastoplasticShearState {
    double elasticDisplacementMeters;
    double plasticDisplacementMeters;
    double accumulatedBoundaryWorkJoules;
    double accumulatedPlasticWorkJoules;
};

} // namespace derivean::simulation::elastoplasticShear
