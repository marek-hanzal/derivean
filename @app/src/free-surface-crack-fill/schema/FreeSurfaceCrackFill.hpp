#pragma once

#include "crack-fill-cooling/schema/CrackFillFace.hpp"

#include <vector>

namespace derivean::application::freeSurfaceCrackFill {

struct FreeSurfaceCrackFill {
    std::vector<simulation::crackFillCooling::CrackFillFace> faces;
    double apertureMeters = 0.0;
    double capacityKilograms = 0.0;
    double proofDisplacementMeters = 0.0;
    double placementNeighborForceNewtons = 0.0;
    double firstCutFreePeakTensionPascals = 0.0;
};

} // namespace derivean::application::freeSurfaceCrackFill
