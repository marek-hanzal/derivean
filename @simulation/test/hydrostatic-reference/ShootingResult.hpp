#pragma once
#include "hydrostatic-reference/ShootingState.hpp"

namespace derivean::simulation::test::hydrostaticReference {
struct ShootingResult {
    double centralPressurePascals;
    double centralDensityKilogramsPerCubicMeter;
    double interiorRadiusMeters;
    double interiorPressurePascals;
    double interiorDensityKilogramsPerCubicMeter;
    double exteriorDensityKilogramsPerCubicMeter;
    ShootingState surface;
};
} // namespace derivean::simulation::test::hydrostaticReference
