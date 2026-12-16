#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

[[nodiscard]] std::size_t directionalEdgeIndex(bool isHorizontalAxis, std::uint32_t row, std::uint32_t column,
                                               std::uint32_t side) noexcept {
    return isHorizontalAxis ? horizontalInternalEdgeIndex(row, column, side)
                            : verticalInternalEdgeIndex(row, column, side);
}

[[nodiscard]] double sampleCellAxisVelocityMetersPerSecond(std::span<const SurfaceFlowCellState> cells,
                                                           std::span<const double> discharges, std::uint32_t side,
                                                           bool isHorizontalAxis, std::uint32_t row,
                                                           std::uint32_t column) noexcept {
    const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
    const double depth = cells[cellIndex].mobileDepthMeters;
    if (!(depth > defaultWettingThresholdMeters)) {
        return 0.0;
    }
    const double safeDepth = std::max(depth, defaultMinimumMobileDepthMeters);
    const std::uint32_t axisCoordinate = isHorizontalAxis ? column : row;
    double sum = 0.0;
    int count = 0;
    if (axisCoordinate > 0U) {
        const std::uint32_t edgeRow = isHorizontalAxis ? row : (row - 1U);
        const std::uint32_t edgeColumn = isHorizontalAxis ? (column - 1U) : column;
        sum += discharges[directionalEdgeIndex(isHorizontalAxis, edgeRow, edgeColumn, side)];
        ++count;
    }
    if (axisCoordinate + 1U < side) {
        sum += discharges[directionalEdgeIndex(isHorizontalAxis, row, column, side)];
        ++count;
    }
    return count > 0 ? ((sum / static_cast<double>(count)) / safeDepth) : 0.0;
}

[[nodiscard]] double evaluateAxisVelocityDerivativePerSecond(std::span<const double> discharges, std::uint32_t side,
                                                             double spacing, bool isHorizontalAxis, std::uint32_t row,
                                                             std::uint32_t column, double safeDepth) noexcept {
    const std::uint32_t axisCoordinate = isHorizontalAxis ? column : row;
    const auto edgeVelocity = [&](std::uint32_t edgeOffset) noexcept {
        const std::uint32_t edgeRow = isHorizontalAxis ? row : edgeOffset;
        const std::uint32_t edgeColumn = isHorizontalAxis ? edgeOffset : column;
        return discharges[directionalEdgeIndex(isHorizontalAxis, edgeRow, edgeColumn, side)] / safeDepth;
    };
    if (axisCoordinate > 0U && axisCoordinate + 1U < side) {
        return (edgeVelocity(axisCoordinate) - edgeVelocity(axisCoordinate - 1U)) / spacing;
    }
    if (axisCoordinate == 0U && side >= 3U) {
        return (edgeVelocity(1U) - edgeVelocity(0U)) / spacing;
    }
    if (axisCoordinate + 1U == side && side >= 3U) {
        return (edgeVelocity(side - 2U) - edgeVelocity(side - 3U)) / spacing;
    }
    return 0.0;
}

} // namespace

double computeRadiativeSkinThicknessMeters(double mobileDepthMeters) noexcept {
    if (!std::isfinite(mobileDepthMeters) || !(mobileDepthMeters > 0.0)) {
        return 0.0;
    }
    return std::min(defaultRadiativeSurfaceSkinThicknessMeters, 0.5 * mobileDepthMeters);
}

double evaluateTileCellKinematicSkinRenewalRatePerSecond(std::span<const SurfaceFlowCellState> tileCells,
                                                         std::span<const double> tileDischargesSquareMetersPerSecond,
                                                         std::uint32_t gridSideCells, double cellSpacingMeters,
                                                         std::uint32_t row, std::uint32_t column,
                                                         double preStepSurfaceElevationMeters,
                                                         double substepSeconds) noexcept {
    const std::uint32_t side = gridSideCells;
    if (side < 2U || !(cellSpacingMeters > 0.0) || !(substepSeconds > 0.0)) {
        return 0.0;
    }
    const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
    const auto& cell = tileCells[cellIndex];
    if (!(cell.mobileDepthMeters > defaultWettingThresholdMeters)) {
        return 0.0;
    }

    const double safeDepth = std::max(cell.mobileDepthMeters, defaultMinimumMobileDepthMeters);
    const double derivativeEastWithRespectToEast = evaluateAxisVelocityDerivativePerSecond(
        tileDischargesSquareMetersPerSecond, side, cellSpacingMeters, true, row, column, safeDepth);
    const double derivativeSouthWithRespectToSouth = evaluateAxisVelocityDerivativePerSecond(
        tileDischargesSquareMetersPerSecond, side, cellSpacingMeters, false, row, column, safeDepth);

    const std::uint32_t northRow = row > 0U ? (row - 1U) : row;
    const std::uint32_t southRow = (row + 1U < side) ? (row + 1U) : row;
    const double verticalSpanMeters = static_cast<double>(southRow - northRow) * cellSpacingMeters;
    const double derivativeEastWithRespectToSouth =
        verticalSpanMeters > 0.0
            ? (sampleCellAxisVelocityMetersPerSecond(tileCells, tileDischargesSquareMetersPerSecond, side, true,
                                                     southRow, column) -
               sampleCellAxisVelocityMetersPerSecond(tileCells, tileDischargesSquareMetersPerSecond, side, true,
                                                     northRow, column)) /
                  verticalSpanMeters
            : 0.0;

    const std::uint32_t westColumn = column > 0U ? (column - 1U) : column;
    const std::uint32_t eastColumn = (column + 1U < side) ? (column + 1U) : column;
    const double horizontalSpanMeters = static_cast<double>(eastColumn - westColumn) * cellSpacingMeters;
    const double derivativeSouthWithRespectToEast =
        horizontalSpanMeters > 0.0
            ? (sampleCellAxisVelocityMetersPerSecond(tileCells, tileDischargesSquareMetersPerSecond, side, false, row,
                                                     eastColumn) -
               sampleCellAxisVelocityMetersPerSecond(tileCells, tileDischargesSquareMetersPerSecond, side, false, row,
                                                     westColumn)) /
                  horizontalSpanMeters
            : 0.0;

    const double positiveDivergence =
        std::max(0.0, derivativeEastWithRespectToEast + derivativeSouthWithRespectToSouth);
    const double excessTensileDivergence = std::max(0.0, positiveDivergence - defaultSkinTensileYieldRatePerSecond);
    const double symmetricShear = 0.5 * (derivativeEastWithRespectToSouth + derivativeSouthWithRespectToEast);
    const double strainRateNorm = std::sqrt(derivativeEastWithRespectToEast * derivativeEastWithRespectToEast +
                                            derivativeSouthWithRespectToSouth * derivativeSouthWithRespectToSouth +
                                            2.0 * symmetricShear * symmetricShear);
    const double excessShearStrainRate = std::max(0.0, strainRateNorm - defaultSkinShearYieldStrainRatePerSecond);

    const double currentSurfaceElevationMeters = cell.bedElevationMeters + cell.mobileDepthMeters;
    const double verticalSurfaceSpeedMetersPerSecond =
        std::abs(currentSurfaceElevationMeters - preStepSurfaceElevationMeters) / substepSeconds;
    const double excessWaveFlexureSpeed =
        std::max(0.0, verticalSurfaceSpeedMetersPerSecond - defaultSkinWaveFlexureThresholdMetersPerSecond);

    const double renewalRatePerSecond = (excessTensileDivergence / defaultSkinTensileRuptureStrain) +
                                        (excessShearStrainRate / defaultSkinShearRuptureStrain) +
                                        (excessWaveFlexureSpeed / defaultSkinWaveFlexureLengthScaleMeters);
    return std::clamp(renewalRatePerSecond, 0.0, defaultMaximumSkinRenewalRatePerSecond);
}

double evaluateCellKinematicSkinRenewalRatePerSecond(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                                     std::uint32_t column, double preStepSurfaceElevationMeters,
                                                     double substepSeconds) noexcept {
    return evaluateTileCellKinematicSkinRenewalRatePerSecond(
        patch.state.cells, patch.state.edgeUnitDischargesSquareMetersPerSecond, patch.gridSideCells,
        patch.cellSpacingMeters, row, column, preStepSurfaceElevationMeters, substepSeconds);
}

} // namespace derivean::engine::surfaceFlowPatch
