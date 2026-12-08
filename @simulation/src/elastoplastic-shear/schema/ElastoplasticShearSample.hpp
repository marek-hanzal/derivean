#pragma once

namespace derivean::simulation::elastoplasticShear {

struct ElastoplasticShearSample {
    double planeSeparationMeters;
    double loadedAreaSquareMeters;
    double shearModulusPascals;
    double shearYieldStressPascals;
};

} // namespace derivean::simulation::elastoplasticShear
