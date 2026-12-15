#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeArcRadians = 0.0;
    double centerArcRadians = 0.0;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
    Vector3Double outwardTangentFromFirst;
    Vector3Double outwardTangentFromSecond;
    Vector3Double voronoiStartDirection;
    Vector3Double voronoiEndDirection;
    Vector3Double midpointDirection;
};

} // namespace derivean::world::voronoiSphere
