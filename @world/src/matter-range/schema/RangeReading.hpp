#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-range/schema/RangeEndpoint.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter-range/schema/StrictExceedance.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>
#include <optional>
#include <string>

namespace derivean::world {
struct RangeReading {
    std::shared_ptr<const MaterialFields> fields;
    SpaceBox box;
    RangeRequest request;
    QueryNumericalQuality quality = QueryNumericalQuality::unresolved;
    bool touchesMatter = false;
    bool hasPositiveVolume = false;
    std::optional<RangeEndpoint> minimum;
    std::optional<RangeEndpoint> maximum;
    std::optional<StrictExceedance> strictExceedance;
    std::string reason;
};
} // namespace derivean::world
