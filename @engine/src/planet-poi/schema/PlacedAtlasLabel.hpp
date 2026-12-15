#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"

#include <cstddef>
#include <string>

namespace derivean::engine::planetPointOfInterest {

struct PlacedAtlasLabel {
    std::size_t catalogIndex = 0U;
    PointOfInterestCategory category = PointOfInterestCategory::Peak;
    std::string displayText;
    double screenLeftPixels = 0.0;
    double screenTopPixels = 0.0;
    double widthPixels = 0.0;
    double heightPixels = 0.0;
};

} // namespace derivean::engine::planetPointOfInterest
