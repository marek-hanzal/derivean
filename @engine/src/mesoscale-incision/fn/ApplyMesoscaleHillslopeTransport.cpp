#include "mesoscale-incision/fn/ApplyMesoscaleHillslopeTransport.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

void applyMesoscaleHillslopeTransport(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters,
                                      std::span<const double> nodeDiffusivitySquareMetersPerYear,
                                      std::span<const double> nodeCriticalGradient) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const double spacingMeters = std::max(tile.nodeSpacingMeters, 1.0);
    const double inverseSpacing = 1.0 / spacingMeters;
    const double cellAreaSquareMeters = spacingMeters * spacingMeters;
    const double stepOverSpacingSquared = parameters.stepDurationYears / (spacingMeters * spacingMeters);

    auto& workspace = detail::acquireMesoscaleTileSolverWorkspace();
    workspace.hillslopeElevationDeltaMeters.assign(nodeCount, 0.0);
    workspace.hillslopeTalusGainMeters.assign(nodeCount, 0.0);
    auto& elevationDeltaMeters = workspace.hillslopeElevationDeltaMeters;
    auto& talusGainMeters = workspace.hillslopeTalusGainMeters;
    double boundaryExportVolumeCubicMeters = 0.0;

    const auto accumulatePairFlux = [&](std::uint32_t firstRow, std::uint32_t firstColumn, std::uint32_t secondRow,
                                        std::uint32_t secondColumn) noexcept {
        const std::uint32_t firstIndex = firstRow * gridSide + firstColumn;
        const std::uint32_t secondIndex = secondRow * gridSide + secondColumn;
        const bool firstPinned = detail::isPinnedOrOutletTileNode(tile, firstRow, firstColumn, firstIndex);
        const bool secondPinned = detail::isPinnedOrOutletTileNode(tile, secondRow, secondColumn, secondIndex);
        if (firstPinned && secondPinned) {
            return;
        }
        const double elevationDifference =
            tile.surfaceElevationMeters[secondIndex] - tile.surfaceElevationMeters[firstIndex];
        const double slopeMagnitude = std::abs(elevationDifference) * inverseSpacing;
        if (!(slopeMagnitude > 1.0e-7)) {
            return;
        }

        const double edgeCriticalSlope =
            std::max(0.5 * (nodeCriticalGradient[firstIndex] + nodeCriticalGradient[secondIndex]), 0.25);
        const double edgeBaseDiffusivity =
            0.5 * (nodeDiffusivitySquareMetersPerYear[firstIndex] + nodeDiffusivitySquareMetersPerYear[secondIndex]);
        const double slopeRatio = slopeMagnitude / edgeCriticalSlope;
        const double slopeRatioSquared = std::min(slopeRatio * slopeRatio, maximumNonlinearSlopeRatioSquared);
        const double nonlinearDiffusivity = edgeBaseDiffusivity / (1.0 - slopeRatioSquared);
        const double diffusionNumber =
            std::min(nonlinearDiffusivity * stepOverSpacingSquared, maximumStableHillslopeDiffusionNumber);

        // Positive fluxMeters moves solid mass from secondIndex down to firstIndex symmetrically.
        double fluxMeters = diffusionNumber * elevationDifference;
        const std::uint32_t donorIndex = fluxMeters > 0.0 ? secondIndex : firstIndex;
        const double donorHeadroom =
            std::max(0.0, tile.surfaceElevationMeters[donorIndex] - tile.baseLevelElevationMeters[donorIndex]);
        const double maximumSafeFluxMeters = 0.20 * donorHeadroom;
        fluxMeters = std::clamp(fluxMeters, -maximumSafeFluxMeters, maximumSafeFluxMeters);

        if (!firstPinned) {
            elevationDeltaMeters[firstIndex] += fluxMeters;
        } else {
            boundaryExportVolumeCubicMeters += fluxMeters * cellAreaSquareMeters;
        }
        if (!secondPinned) {
            elevationDeltaMeters[secondIndex] -= fluxMeters;
        } else {
            boundaryExportVolumeCubicMeters -= fluxMeters * cellAreaSquareMeters;
        }

        if (slopeMagnitude > talusGenerationCriticalSlopeRatio * edgeCriticalSlope) {
            const std::uint32_t downhillIndex = fluxMeters > 0.0 ? firstIndex : secondIndex;
            if (!detail::isPinnedOrOutletTileNode(tile, downhillIndex / gridSide, downhillIndex % gridSide,
                                                  downhillIndex)) {
                talusGainMeters[downhillIndex] += std::abs(fluxMeters);
            }
        }
    };

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            if (columnIndex + 1U < gridSide) {
                accumulatePairFlux(rowIndex, columnIndex, rowIndex, columnIndex + 1U);
            }
            if (rowIndex + 1U < gridSide) {
                accumulatePairFlux(rowIndex, columnIndex, rowIndex + 1U, columnIndex);
            }
        }
    }

    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        tile.surfaceElevationMeters[nodeIndex] += elevationDeltaMeters[nodeIndex];
        tile.talusDepthMeters[nodeIndex] =
            std::min(tile.talusDepthMeters[nodeIndex] + talusGainMeters[nodeIndex], 120.0);
    }
    tile.cumulativeBoundaryHillslopeExportCubicMeters += boundaryExportVolumeCubicMeters;
}

} // namespace derivean::engine::mesoscaleIncision
