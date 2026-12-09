#pragma once

#include "free-surface-fracture/schema/FreeSurfaceCrackThreshold.hpp"

namespace derivean::application {

struct FreeSurfaceFractureScreening {
    FreeSurfaceCrackThreshold upperFaceAtLowerToughness;
    FreeSurfaceCrackThreshold lowerFaceAtLowerToughness;
    FreeSurfaceCrackThreshold upperFaceAtUpperToughness;
    FreeSurfaceCrackThreshold lowerFaceAtUpperToughness;
};

} // namespace derivean::application
