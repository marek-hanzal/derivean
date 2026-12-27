#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

double sampleLocalSurfaceFlowMagmaThicknessMeters(const LocalSurfaceFlowSnapshot& patch,
                                                  glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidLocalSurfaceFlowSnapshot(patch) || patch.ambientOnly ||
        patch.fluidKind == SurfaceFlowFluidKind::Water) {
        return 0.0;
    }
    detail::LocalFlowBilinearCellStencil stencil{};
    if (!detail::resolveLocalFlowBilinearCellStencil(patch, surfaceDirection, stencil)) {
        return 0.0;
    }
    const std::size_t expectedCells = stencil.stride * stencil.stride;
    const bool hasMobileDepth = patch.mobileDepthMeters.size() >= expectedCells;
    const bool hasAccretedThickness = patch.accretedBedThicknessMeters.size() >= expectedCells;
    if (!hasMobileDepth && !hasAccretedThickness) {
        return 1.0;
    }
    const auto readCellThicknessMeters = [&](std::size_t row, std::size_t column) noexcept -> double {
        const std::size_t cellIndex = row * stencil.stride + column;
        const double mobileMeters = hasMobileDepth && std::isfinite(patch.mobileDepthMeters[cellIndex])
                                        ? std::max(0.0, static_cast<double>(patch.mobileDepthMeters[cellIndex]))
                                        : 0.0;
        const double accretedMeters =
            hasAccretedThickness && std::isfinite(patch.accretedBedThicknessMeters[cellIndex])
                ? std::max(0.0, static_cast<double>(patch.accretedBedThicknessMeters[cellIndex]))
                : 0.0;
        return mobileMeters + accretedMeters;
    };
    const double thickness00 = readCellThicknessMeters(stencil.firstRowIndex, stencil.firstColumnIndex);
    const double thickness10 = readCellThicknessMeters(stencil.firstRowIndex, stencil.secondColumnIndex);
    const double thickness01 = readCellThicknessMeters(stencil.secondRowIndex, stencil.firstColumnIndex);
    const double thickness11 = readCellThicknessMeters(stencil.secondRowIndex, stencil.secondColumnIndex);
    return (1.0 - stencil.weightEast) * (1.0 - stencil.weightSouth) * thickness00 +
           stencil.weightEast * (1.0 - stencil.weightSouth) * thickness10 +
           (1.0 - stencil.weightEast) * stencil.weightSouth * thickness01 +
           stencil.weightEast * stencil.weightSouth * thickness11;
}

} // namespace derivean::engine::surfaceExplorer
