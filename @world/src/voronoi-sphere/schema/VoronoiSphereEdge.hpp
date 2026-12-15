#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeArcRadians = 0.0;
    double centerArcRadians = 0.0;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
    core::Vector3Double outwardTangentFromFirst;
    core::Vector3Double outwardTangentFromSecond;
    core::Vector3Double voronoiStartDirection;
    core::Vector3Double voronoiEndDirection;
    core::Vector3Double midpointDirection;
};

} // namespace derivean::world::voronoiSphere
