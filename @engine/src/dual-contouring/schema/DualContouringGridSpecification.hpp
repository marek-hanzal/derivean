#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

struct DualContouringGridSpecification {
    glm::dvec3 originMeters{};
    double cellSpacingMeters = 0.25;
    std::uint32_t cellCountX = 8U;
    std::uint32_t cellCountY = 8U;
    std::uint32_t cellCountZ = 8U;
    std::uint32_t horizontalInteriorCellMargin = 0U;
    std::uint32_t verticalInteriorCellMargin = 0U;
    double relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold;
    double creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees;
    bool clampVerticesToCells = true;
};

} // namespace derivean::engine::dualContouring
