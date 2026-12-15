#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"

#include <cstddef>

namespace derivean::engine::planetPointOfInterest {

struct ProjectedPointOfInterest {
    std::size_t catalogIndex = 0U;
    PointOfInterestCategory category = PointOfInterestCategory::Peak;
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    double normalizedHorizontal = 0.0;
    double normalizedVertical = 0.0;
};

} // namespace derivean::engine::planetPointOfInterest
