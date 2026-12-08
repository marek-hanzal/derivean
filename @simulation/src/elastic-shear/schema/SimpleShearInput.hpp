#pragma once

namespace derivean::simulation::elasticShear {

struct SimpleShearInput {
    double planeSeparationMeters;
    double loadedAreaSquareMeters;
    double shearModulusPascals;
    double tangentialForceNewtons;
};

} // namespace derivean::simulation::elasticShear
