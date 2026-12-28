#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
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
    const std::array<double, 4U> cornerThicknessesMeters{{
        readCellThicknessMeters(stencil.firstRowIndex, stencil.firstColumnIndex),
        readCellThicknessMeters(stencil.firstRowIndex, stencil.secondColumnIndex),
        readCellThicknessMeters(stencil.secondRowIndex, stencil.firstColumnIndex),
        readCellThicknessMeters(stencil.secondRowIndex, stencil.secondColumnIndex),
    }};
    const std::array<double, 4U> cornerWeights{{
        (1.0 - stencil.weightEast) * (1.0 - stencil.weightSouth),
        stencil.weightEast * (1.0 - stencil.weightSouth),
        (1.0 - stencil.weightEast) * stencil.weightSouth,
        stencil.weightEast * stencil.weightSouth,
    }};
    double interpolatedThicknessMeters = 0.0;
    double occupiedWeightSum = 0.0;
    bool allOccupied = true;
    bool allEmpty = true;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const double thicknessMeters = cornerThicknessesMeters[cornerIndex];
        interpolatedThicknessMeters += cornerWeights[cornerIndex] * thicknessMeters;
        const bool isOccupied = thicknessMeters > static_cast<double>(localSurfaceFlowWettingThresholdMeters);
        if (isOccupied) {
            occupiedWeightSum += cornerWeights[cornerIndex];
        }
        allOccupied = allOccupied && isOccupied;
        allEmpty = allEmpty && !isOccupied;
    }
    if (allEmpty) {
        return 0.0;
    }
    if (allOccupied) {
        return interpolatedThicknessMeters;
    }
    const float occupancyBlend = computeShorelineOverlayOccupancyBlend(occupiedWeightSum, interpolatedThicknessMeters);
    return static_cast<double>(occupancyBlend) * interpolatedThicknessMeters;
}

} // namespace derivean::engine::surfaceExplorer
