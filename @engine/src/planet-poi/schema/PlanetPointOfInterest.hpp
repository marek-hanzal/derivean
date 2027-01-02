#pragma once

#include "planet-poi/schema/PointOfInterestCategory.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <string>

namespace derivean::engine::planetPointOfInterest {

struct PlanetPointOfInterest {
    stringIdentifier::StringIdentifier stableIdentifier{};
    PointOfInterestCategory category = PointOfInterestCategory::Peak;
    std::string title;
    std::string detailSummary;
    core::Vector3Double unitDirection{};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double primaryMetricValue = 0.0;
    double prominenceScore = 0.0;
    std::uint32_t columnIndex = 0U;
    bool isNamedLandmark = false;
};

} // namespace derivean::engine::planetPointOfInterest
