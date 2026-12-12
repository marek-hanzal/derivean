#pragma once

#include "world-cut/schema/CarriedCut.hpp"
#include "world-cut/schema/CutMoments.hpp"
#include "world-frame/fn/Transform.hpp"

namespace derivean::world {

[[nodiscard]] CarriedCut sphericalCut(const MetricCube& source, double radiusMeters, bool inside);
[[nodiscard]] CarriedCut positionedCut(CarriedCut local, const MaterialFrame& cubeFrame,
                                       Vector3Double probeCenterMeters);
[[nodiscard]] bool acceptsPoint(const CarriedCut& cut, Vector3Double offset);
[[nodiscard]] std::optional<CutMoments> cutMoments(CarriedCut local, double edgeMeters);

} // namespace derivean::world
