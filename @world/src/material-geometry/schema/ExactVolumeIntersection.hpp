#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include <vector>

namespace derivean::world {
struct ExactVolumeIntersection {
    ExactVolumeMoments moments;
    std::vector<ExactPosition> vertices;
};
} // namespace derivean::world
