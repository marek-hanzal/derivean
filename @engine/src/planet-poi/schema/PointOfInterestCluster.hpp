#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

struct PointOfInterestCluster {
    std::string stableIdentifier;
    PointOfInterestCategory primaryCategory = PointOfInterestCategory::Peak;
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    std::vector<std::size_t> memberIndices;
};

} // namespace derivean::engine::planetPointOfInterest
