#pragma once

#include "math/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::sphere {

struct VoronoiSphereEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double edgeLengthMeters = 0.0;
    double centerDistanceMeters = 0.0;
    math::Vector3Double outwardTangentFromFirst;
    math::Vector3Double outwardTangentFromSecond;
    math::Vector3Double voronoiStartDirection;
    math::Vector3Double voronoiEndDirection;
    math::Vector3Double midpointDirection;
};

} // namespace derivean::simulation::sphere
