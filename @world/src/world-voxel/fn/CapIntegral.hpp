#pragma once

#include "world-voxel/schema/FacePolygon.hpp"
#include "world-voxel/schema/RadialCut.hpp"

namespace derivean::world::intersection {

double capIntegral(const FacePolygon& polygon, const RadialCut& cut, double normalDistance, double tolerance);

} // namespace derivean::world::intersection
