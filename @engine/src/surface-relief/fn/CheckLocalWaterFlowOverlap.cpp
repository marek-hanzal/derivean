#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <cstddef>

namespace derivean::engine::surfaceExplorer {

bool chartBoundsOverlapWetWaterFlowCells(const LocalSurfaceFlowSnapshot& patch, const SurfaceExplorer& explorer,
                                         double radiusMeters, glm::dvec2 minimumChartMeters,
                                         glm::dvec2 maximumChartMeters) noexcept {
    const std::size_t side = static_cast<std::size_t>(patch.gridSideCells);
    if (patch.fluidKind != SurfaceFlowFluidKind::Water || side < 2U || !(patch.cellSpacingMeters > 0.0) ||
        patch.mobileDepthMeters.size() < side * side || patch.initialWaterMask.size() < side * side ||
        !(radiusMeters > 0.0)) {
        return true;
    }
    const detail::LocalFlowChartCellRange range = detail::projectChartBoundsOntoLocalFlowCells(
        patch, explorer, radiusMeters, minimumChartMeters, maximumChartMeters, 2);
    if (range.conservativeFallback) {
        return true;
    }
    if (!range.valid) {
        return false;
    }
    if ((range.endRow - range.startRow + 1) * (range.endColumn - range.startColumn + 1) > 4096) {
        return true;
    }
    for (int row = range.startRow; row <= range.endRow; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (int column = range.startColumn; column <= range.endColumn; ++column) {
            const std::size_t cellIndex = rowOffset + static_cast<std::size_t>(column);
            if (patch.mobileDepthMeters[cellIndex] > localSurfaceFlowWettingThresholdMeters ||
                patch.initialWaterMask[cellIndex] != 0U) {
                return true;
            }
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer
