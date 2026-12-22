#pragma once

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline double computePairCellsWetDepthMetersInline(
    const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
    const simulation::surfaceFlow::SurfaceFlowCellState& secondCell) noexcept {
    if (firstCell.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters ||
        secondCell.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters) {
        return 0.0;
    }
    const double sill = std::max(firstCell.bedElevationMeters, secondCell.bedElevationMeters);
    const double highestSurface = std::max(firstCell.bedElevationMeters + firstCell.mobileDepthMeters,
                                           secondCell.bedElevationMeters + secondCell.mobileDepthMeters);
    if (!(highestSurface > sill)) {
        return 0.0;
    }
    return std::min(0.5 * (firstCell.mobileDepthMeters + secondCell.mobileDepthMeters), highestSurface - sill);
}

[[nodiscard]] inline double sampleCenteredOrthogonalDischarge(bool horizontalEdge, std::uint32_t row,
                                                              std::uint32_t column, std::uint32_t side,
                                                              std::span<const double> discharges,
                                                              const TileFourBorderDischarges& borders) noexcept {
    double sum = 0.0;
    int count = 0;
    if (horizontalEdge) {
        if (row > 0U) {
            sum += discharges[verticalInternalEdgeIndex(row - 1U, column, side)] +
                   discharges[verticalInternalEdgeIndex(row - 1U, column + 1U, side)];
            count += 2;
        } else if (borders.north.valid()) {
            sum += borders.north.readAxisAlignedDischarge(column) + borders.north.readAxisAlignedDischarge(column + 1U);
            count += 2;
        }
        if (row + 1U < side) {
            sum += discharges[verticalInternalEdgeIndex(row, column, side)] +
                   discharges[verticalInternalEdgeIndex(row, column + 1U, side)];
            count += 2;
        } else if (borders.south.valid()) {
            sum += borders.south.readAxisAlignedDischarge(column) + borders.south.readAxisAlignedDischarge(column + 1U);
            count += 2;
        }
    } else {
        if (column > 0U) {
            sum += discharges[horizontalInternalEdgeIndex(row, column - 1U, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column - 1U, side)];
            count += 2;
        } else if (borders.west.valid()) {
            sum += borders.west.readAxisAlignedDischarge(row) + borders.west.readAxisAlignedDischarge(row + 1U);
            count += 2;
        }
        if (column + 1U < side) {
            sum += discharges[horizontalInternalEdgeIndex(row, column, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column, side)];
            count += 2;
        } else if (borders.east.valid()) {
            sum += borders.east.readAxisAlignedDischarge(row) + borders.east.readAxisAlignedDischarge(row + 1U);
            count += 2;
        }
    }
    return count > 0 ? (sum / static_cast<double>(count)) : 0.0;
}

// Advances staggered internal edge discharges across rows [beginRow, clampedEndRow) through Arakawa C-grid Coriolis.
void advanceTileRowStripCoriolisRotation(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                         std::span<const glm::dvec3> cellDirectionsUnit,
                                         std::span<const double> readInternalDischarges,
                                         std::span<double> writeInternalDischarges,
                                         const TileFourBorderDischarges& borderDischarges, std::uint32_t side,
                                         std::uint32_t beginRow, std::uint32_t clampedEndRow,
                                         double planetSpinAngularVelocityRadiansPerSecond, double substepSeconds,
                                         const TileCoriolisRotationCache* coriolisCache) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
