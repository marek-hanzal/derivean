#pragma once

#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct LocalFlowBilinearCellStencil {
    std::size_t stride = 0U;
    std::size_t firstColumnIndex = 0U;
    std::size_t secondColumnIndex = 0U;
    std::size_t firstRowIndex = 0U;
    std::size_t secondRowIndex = 0U;
    double weightEast = 0.0;
    double weightSouth = 0.0;
    double radialDistanceMeters = 0.0;
};

[[nodiscard]] inline bool resolveLocalFlowBilinearCellStencil(const LocalSurfaceFlowSnapshot& patch,
                                                              glm::dvec3 surfaceDirection,
                                                              LocalFlowBilinearCellStencil& stencilOut) noexcept {
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return false;
    }
    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= patch.halfExtentMeters) {
        return false;
    }
    const double side = static_cast<double>(patch.gridSideCells);
    const double continuousEast =
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth =
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t firstColumnIndex = static_cast<std::size_t>(continuousEast);
    const std::size_t firstRowIndex = static_cast<std::size_t>(continuousSouth);
    const std::size_t maximumIndex = static_cast<std::size_t>(patch.gridSideCells - 1U);
    stencilOut = LocalFlowBilinearCellStencil{
        .stride = static_cast<std::size_t>(patch.gridSideCells),
        .firstColumnIndex = firstColumnIndex,
        .secondColumnIndex = std::min(firstColumnIndex + 1U, maximumIndex),
        .firstRowIndex = firstRowIndex,
        .secondRowIndex = std::min(firstRowIndex + 1U, maximumIndex),
        .weightEast = continuousEast - static_cast<double>(firstColumnIndex),
        .weightSouth = continuousSouth - static_cast<double>(firstRowIndex),
        .radialDistanceMeters = radialDistance,
    };
    return true;
}

} // namespace derivean::engine::surfaceExplorer::detail
