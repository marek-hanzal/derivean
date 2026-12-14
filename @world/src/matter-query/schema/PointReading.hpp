#pragma once
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/PointProperties.hpp"
#include <memory>
#include <optional>
#include <string>

namespace derivean::world {
struct PointReading {
    std::shared_ptr<const MaterialFields> fields;
    // Aggregate properties and index of the owning inventory entry.
    std::optional<PointProperties> material;
    Vector3Double positionMeters;
    std::optional<Vector3Double> towardDirection;
    std::optional<MaterialFieldSample> sample;
    QueryNumericalQuality quality = QueryNumericalQuality::analytic;
    std::string reason;
};
} // namespace derivean::world
