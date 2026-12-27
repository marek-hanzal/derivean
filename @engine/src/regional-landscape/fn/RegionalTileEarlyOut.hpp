#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

[[nodiscard]] inline double interpolateColumnDouble(const std::vector<double>& values,
                                                    const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                    const std::array<double, 3U>& barycentricWeights,
                                                    double fallbackValue = 0.0) noexcept {
    if (vertexCellIndices[0U] >= values.size() || vertexCellIndices[1U] >= values.size() ||
        vertexCellIndices[2U] >= values.size()) {
        return fallbackValue;
    }
    const double value = barycentricWeights[0U] * values[vertexCellIndices[0U]] +
                         barycentricWeights[1U] * values[vertexCellIndices[1U]] +
                         barycentricWeights[2U] * values[vertexCellIndices[2U]];
    return std::isfinite(value) ? value : fallbackValue;
}

[[nodiscard]] inline double interpolateSurfaceAccessibleLiquidFraction(
    std::span<const float> cellLiquidMassFractions, const simulation::planetColumns::PlanetColumns& columns,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights) noexcept {
    const bool hasCellBuffer = vertexCellIndices[0U] < cellLiquidMassFractions.size() &&
                               vertexCellIndices[1U] < cellLiquidMassFractions.size() &&
                               vertexCellIndices[2U] < cellLiquidMassFractions.size();
    double weightedSum = 0.0;
    for (std::size_t cornerIndex = 0U; cornerIndex < 3U; ++cornerIndex) {
        const std::uint32_t cellIndex = vertexCellIndices[cornerIndex];
        const double rawLiquidFraction =
            hasCellBuffer
                ? static_cast<double>(cellLiquidMassFractions[cellIndex])
                : (cellIndex < columns.surfaceLiquidFraction.size() ? columns.surfaceLiquidFraction[cellIndex] : 0.0);
        weightedSum += barycentricWeights[cornerIndex] * surfaceExplorer::evaluateColumnEffectiveSurfaceLiquidFraction(
                                                             columns, cellIndex, rawLiquidFraction);
    }
    return std::isfinite(weightedSum) ? std::clamp(weightedSum, 0.0, 1.0) : 0.0;
}

// Fast 9x9 probe (< 0.02 ms) skipping deep abyssal ocean (> 600 m below water surface) and molten magma ocean tiles.
[[nodiscard]] inline bool isRegionalTileUniformZero(const RegionalLandscapeTileKey& tileKey,
                                                    const RegionalTileSolveInputs& solveInputs) noexcept {
    const auto& grid = *solveInputs.grid;
    const auto& columns = *solveInputs.sourceColumns;
    const auto& context = *solveInputs.queryContext;
    const bool hasHydrosphere = context.hasAuthoritativeSurfaceWater && context.hydrosphere != nullptr &&
                                context.hydrosphere->cellWaterDepthMeters.size() == grid.totalCellCount &&
                                context.hydrosphere->cellWaterSurfaceElevationMeters.size() == grid.totalCellCount;

    std::array<double, regionalEarlyOutProbeSide> probeCoordinates{};
    const double coordinateSpan = static_cast<double>(regionalTileGridSide - 1U);
    const double inverseIntervals = 1.0 / static_cast<double>(regionalEarlyOutProbeSide - 1U);
    for (std::uint32_t probeSlot = 0U; probeSlot < regionalEarlyOutProbeSide; ++probeSlot) {
        probeCoordinates[probeSlot] = coordinateSpan * (static_cast<double>(probeSlot) * inverseIntervals);
    }
    std::uint32_t hintTriangleIndex = 0U;
    for (std::uint32_t probeRowSlot = 0U; probeRowSlot < regionalEarlyOutProbeSide; ++probeRowSlot) {
        const double gridV = probeCoordinates[probeRowSlot];
        const bool reverseRow = (probeRowSlot & 1U) != 0U;
        for (std::uint32_t probeColumnSlot = 0U; probeColumnSlot < regionalEarlyOutProbeSide; ++probeColumnSlot) {
            const std::uint32_t effectiveSlot =
                reverseRow ? (regionalEarlyOutProbeSide - 1U - probeColumnSlot) : probeColumnSlot;
            const glm::dvec3 unitDirection = regionalTileGridNodeToUnitDirection(
                tileKey, solveInputs.tilesPerCubeFace, probeCoordinates[effectiveSlot], gridV);
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                grid, core::Vector3Double{unitDirection.x, unitDirection.y, unitDirection.z}, hintTriangleIndex, false);
            const double temperatureKelvin = interpolateColumnDouble(
                columns.surfaceTemperatureKelvin, location.vertexCellIndices, location.barycentricWeights, 288.0);
            const double liquidFraction = interpolateSurfaceAccessibleLiquidFraction(
                context.cellLiquidMassFractions, columns, location.vertexCellIndices, location.barycentricWeights);
            if (temperatureKelvin >= moltenTemperatureUpperKelvin || liquidFraction >= moltenLiquidUpperFraction) {
                continue;
            }
            const double macroElevationMeters = interpolateColumnDouble(
                columns.elevationMeters, location.vertexCellIndices, location.barycentricWeights, 0.0);
            if (hasHydrosphere) {
                const auto wetBasin = surfaceExplorer::detail::resolveHydrosphereWetBasin(
                    *context.hydrosphere, location.vertexCellIndices, location.barycentricWeights, false);
                if (wetBasin.valid &&
                    (wetBasin.localWaterSurfaceElevationMeters - macroElevationMeters) > abyssalOceanSkipDepthMeters) {
                    continue;
                }
            }
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::regionalLandscape::detail
