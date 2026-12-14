#pragma once

#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {
using ShapeDetailTriangle = std::array<world::Vector3Double, 3>;

inline constexpr double shapeDetailInnerRadiusMeters = 0.99547;
inline constexpr double shapeDetailOuterRadiusMeters = 1.000000000000001;

struct ShapeDetailSphereBoundary {
    std::vector<ShapeDetailTriangle> faces;
    double nearestPlaneMeters;
    double farthestVertexMeters;
    world::Vector3Double nearestPlaneUnitNormal;
};

[[nodiscard]] ShapeDetailSphereBoundary certifyShapeDetailSphere(const world::MatterView& view);
} // namespace derivean::engine::test::spatialAccuracy
