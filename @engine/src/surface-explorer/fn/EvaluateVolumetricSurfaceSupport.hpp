#pragma once

#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceExplorer::detail {

// Evaluates the highest walkable/solid 3D volumetric surface elevation (including snowpack, glacier ice, overhangs,
// live craters/fissures/deposited voxels, and open liquid water surface) at chartPositionMeters. Returns std::nullopt
// for non-volumetric planets or consolidated sea-ice columns so callers fall back to the 2.5D continuous heightfield.
[[nodiscard]] inline std::optional<double> evaluateVolumetricColumnTopSurfaceElevationMeters(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec2 chartPositionMeters,
    std::uint32_t& triangleHintInOut) noexcept {
    if (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
        !hasValidSurfaceChartInputs(radiusMeters, chartPositionMeters)) {
        return std::nullopt;
    }
    const surfaceVolumetricTerrain::VolumetricTerrainColumnContext column = sampleVolumetricColumnWithSlopeGradient(
        explorer, *relief.planetaryCells, radiusMeters, chartPositionMeters, triangleHintInOut, &relief);
    if (column.consolidatedSeaIce) {
        return std::nullopt;
    }

    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState =
        (relief.planetaryCells && relief.planetaryCells->processFields.sourceColumns)
            ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
            : nullptr;
    terrainArchetypes::OwnedGeologicalColumnStack ownedGeologicalStack{};
    const terrainArchetypes::PreparedGeologicalColumnStack* geologicalStackPointer = nullptr;
    if (column.hasGeologicalStackRecipe && column.geologicalStackRecipeWeight > 1.0e-5f &&
        !column.overriddenByLiveSurfaceEdit && !column.hasAuthoritativeMoltenSurface) {
        ownedGeologicalStack =
            surfaceVolumetricTerrain::prepareVolumetricGeologicalColumnStack(column, stratigraphyState);
        geologicalStackPointer = &ownedGeologicalStack.columnStack;
    }
    const surfaceVolumetricTerrain::detail::PreparedVolumetricColumn prepared =
        surfaceVolumetricTerrain::detail::prepareVolumetricColumn(column, geologicalStackPointer);
    double topSolidElevationMeters = column.solidBedElevationMeters;
    const bool hasActiveVolumeStack = prepared.geologicalColumnStack != nullptr &&
                                      prepared.geologicalStackRecipe != nullptr &&
                                      prepared.geologicalStackWeight > 1.0e-5;
    const bool hasActiveSculpting = hasActiveVolumeStack || prepared.stratifiedContinuumTileCount > 0U ||
                                    (prepared.hasThreeDimensionalLandArchetype &&
                                     prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5) ||
                                    (prepared.sculptingWeight > 1.0e-6 &&
                                     (prepared.talusWeight > 1.0e-5 || prepared.glacierThicknessMeters > 1.0e-5 ||
                                      prepared.snowThicknessScaleMeters > 1.0e-5));
    if (hasActiveSculpting) {
        const auto samplePreparedDistanceMeters = [&](double elevationMeters) noexcept -> double {
            return surfaceVolumetricTerrain::detail::evaluatePreparedVolumetricSignedDistanceMeters(
                column, prepared, {chartPositionMeters.x, elevationMeters, chartPositionMeters.y});
        };
        double scanTopMeters = column.solidBedElevationMeters + prepared.activeOverhangExtentMeters + 0.50;
        double scanBottomMeters = column.solidBedElevationMeters - prepared.activeUndercutExtentMeters - 0.50;
        for (std::uint8_t tileIndex = 0U; tileIndex < prepared.stratifiedContinuumTileCount; ++tileIndex) {
            const auto* tile = prepared.stratifiedContinuumTiles[tileIndex];
            if (tile != nullptr && tile->active) {
                scanTopMeters = std::max(scanTopMeters, tile->maximumElevationMeters + 0.50);
                scanBottomMeters = std::min(scanBottomMeters, tile->minimumElevationMeters - 0.50);
            }
        }
        for (int expandStep = 0; expandStep < 8 && samplePreparedDistanceMeters(scanTopMeters) <= 0.0; ++expandStep) {
            scanTopMeters += 0.50;
        }
        constexpr double scanStepMeters = 0.25;
        double previousElevationMeters = scanTopMeters;
        double previousDistanceMeters = samplePreparedDistanceMeters(previousElevationMeters);
        const int maximumSteps =
            std::clamp(static_cast<int>(std::ceil((scanTopMeters - scanBottomMeters) / scanStepMeters)) + 1, 4, 256);
        for (int stepIndex = 1; stepIndex <= maximumSteps; ++stepIndex) {
            const double currentElevationMeters =
                std::max(scanBottomMeters, scanTopMeters - static_cast<double>(stepIndex) * scanStepMeters);
            const double currentDistanceMeters = samplePreparedDistanceMeters(currentElevationMeters);
            if (previousDistanceMeters > 0.0 && currentDistanceMeters <= 0.0) {
                double airElevationMeters = previousElevationMeters;
                double solidElevationMeters = currentElevationMeters;
                for (int bisectionIndex = 0; bisectionIndex < 8; ++bisectionIndex) {
                    const double middleElevationMeters = 0.5 * (airElevationMeters + solidElevationMeters);
                    if (samplePreparedDistanceMeters(middleElevationMeters) <= 0.0) {
                        solidElevationMeters = middleElevationMeters;
                    } else {
                        airElevationMeters = middleElevationMeters;
                    }
                }
                topSolidElevationMeters = 0.5 * (airElevationMeters + solidElevationMeters);
                break;
            }
            previousElevationMeters = currentElevationMeters;
            previousDistanceMeters = currentDistanceMeters;
            if (currentElevationMeters <= scanBottomMeters) {
                break;
            }
        }
    }

    if (column.hasWater && !column.consolidatedSeaIce && std::isfinite(column.waterSurfaceElevationMeters)) {
        topSolidElevationMeters = std::max(topSolidElevationMeters, column.waterSurfaceElevationMeters);
    }
    return std::isfinite(topSolidElevationMeters) ? std::optional<double>{topSolidElevationMeters} : std::nullopt;
}

[[nodiscard]] inline std::optional<double> evaluateVolumetricFootprintMaximumElevationMeters(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters,
    glm::dvec2 centerChartMeters) noexcept {
    if (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
        !hasValidSurfaceChartInputs(radiusMeters, centerChartMeters)) {
        return std::nullopt;
    }
    constexpr double diagonalScale = 0.70710678118654752440;
    const double reachMeters = surfaceFootprintReachMeters;
    const std::array<glm::dvec2, 9U> probeOffsets{{
        {0.0, 0.0},
        {reachMeters, 0.0},
        {-reachMeters, 0.0},
        {0.0, reachMeters},
        {0.0, -reachMeters},
        {reachMeters * diagonalScale, reachMeters * diagonalScale},
        {-reachMeters * diagonalScale, reachMeters * diagonalScale},
        {reachMeters * diagonalScale, -reachMeters * diagonalScale},
        {-reachMeters * diagonalScale, -reachMeters * diagonalScale},
    }};
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double highestElevationMeters = -std::numeric_limits<double>::infinity();
    for (const glm::dvec2& offset : probeOffsets) {
        const auto sampledElevation = evaluateVolumetricColumnTopSurfaceElevationMeters(
            explorer, relief, radiusMeters, centerChartMeters + offset, triangleHint);
        if (!sampledElevation.has_value()) {
            return std::nullopt;
        }
        highestElevationMeters = std::max(highestElevationMeters, *sampledElevation);
    }
    return std::isfinite(highestElevationMeters) ? std::optional<double>{highestElevationMeters} : std::nullopt;
}

[[nodiscard]] inline bool hasOpenVolumetricCavityAtFeet(const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                                        double radiusMeters, glm::dvec2 chartPositionMeters,
                                                        double feetElevationMeters,
                                                        double highestSupportElevationMeters) noexcept {
    const double playerHeightDoubleMeters = static_cast<double>(surfacePlayerHeightMeters);
    if (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
        !hasValidSurfaceChartInputs(radiusMeters, chartPositionMeters) || !std::isfinite(feetElevationMeters) ||
        !std::isfinite(highestSupportElevationMeters) ||
        highestSupportElevationMeters <=
            feetElevationMeters + playerHeightDoubleMeters + surfacePlayerContactToleranceMeters) {
        return false;
    }
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const surfaceVolumetricTerrain::VolumetricTerrainColumnContext column = sampleVolumetricColumnWithSlopeGradient(
        explorer, *relief.planetaryCells, radiusMeters, chartPositionMeters, triangleHint, &relief);
    if (column.consolidatedSeaIce) {
        return false;
    }
    // Probe dense body heights from lower contact skin (+0.10 m) to head (+playerHeight) at <= 0.35 m spacing so
    // thin mid-body rock shelves (< 1.62 m) cannot straddle between probes, while confirming an overhead solid roof.
    constexpr std::array<double, 6U> bodyProbeFractions{{0.0, 0.2, 0.4, 0.6, 0.8, 1.0}};
    constexpr double lowerBodyProbeOffsetMeters = 0.10;
    const double probeSpanMeters = std::max(playerHeightDoubleMeters - lowerBodyProbeOffsetMeters, 0.25);
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState =
        (relief.planetaryCells && relief.planetaryCells->processFields.sourceColumns)
            ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
            : nullptr;
    for (const double fraction : bodyProbeFractions) {
        const double probeElevationMeters =
            feetElevationMeters + lowerBodyProbeOffsetMeters + fraction * probeSpanMeters;
        if (evaluateCombinedVolumetricAimSignedDistanceMeters(
                column, {chartPositionMeters.x, probeElevationMeters, chartPositionMeters.y}, nullptr,
                stratigraphyState) <= 0.0) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer::detail
