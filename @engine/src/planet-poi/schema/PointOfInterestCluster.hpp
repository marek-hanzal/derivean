#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

struct PointOfInterestCluster {
    stringIdentifier::StringIdentifier stableIdentifier{};
    PointOfInterestCategory primaryCategory = PointOfInterestCategory::Peak;
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    std::vector<std::size_t> memberIndices;
};

} // namespace derivean::engine::planetPointOfInterest
