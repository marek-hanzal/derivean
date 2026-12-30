// Cohesive owner (266 lines): column and 8-point footprint multi-span air-clearance scanning over VolumeStack and
// stratified tiles.
#include "surface-explorer/fn/EvaluateVolumetricMultiSpanClearance.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/vec3.hpp>
#include <utility>

namespace derivean::engine::surfaceExplorer::detail {
namespace {

[[nodiscard]] double bisectVolumetricZeroCrossingMeters(const auto& sampleSignedDistance, double firstElevation,
                                                        double secondElevation, bool firstIsSolid) noexcept {
    double solidElevation = firstIsSolid ? firstElevation : secondElevation;
    double airElevation = firstIsSolid ? secondElevation : firstElevation;
    for (int bisectionIndex = 0; bisectionIndex < 8; ++bisectionIndex) {
        const double middleElevation = 0.5 * (solidElevation + airElevation);
        if (sampleSignedDistance(middleElevation) <= 0.0) {
            solidElevation = middleElevation;
        } else {
            airElevation = middleElevation;
        }
    }
    return 0.5 * (solidElevation + airElevation);
}

[[nodiscard]] VolumetricMultiSpanAirClearance makeVolumetricAirClearance(
    double floorMeters, double ceilingMeters, double highestRoofMeters, double queryFeetElevationMeters,
    double boundedHeightMeters, bool intervalContainsObserver = true) noexcept {
    const bool hasCeiling = std::isfinite(ceilingMeters);
    const bool sufficientHeight = !hasCeiling || (ceilingMeters - floorMeters >= boundedHeightMeters - 1.0e-6);
    const bool containsObserver =
        intervalContainsObserver && queryFeetElevationMeters >= floorMeters - 0.35 &&
        (!hasCeiling || queryFeetElevationMeters + boundedHeightMeters <= ceilingMeters + 0.10);
    return VolumetricMultiSpanAirClearance{
        .localFloorElevationMeters = floorMeters,
        .localCeilingElevationMeters = ceilingMeters,
        .highestSolidRoofElevationMeters = highestRoofMeters,
        .hasLocalCeiling = hasCeiling,
        .isInsideUnobstructedAirGap = sufficientHeight && containsObserver,
        .isBelowHighestRoof = hasCeiling && ceilingMeters < highestRoofMeters - 1.0e-3,
    };
}

} // namespace

// Evaluates the local multi-span open air interval [localFloor, localCeiling] around queryFeetElevationMeters so WALK
// and FLY traverse under natural rock arches, overhangs, and dissolution cavities without snapping to the top roof.
std::optional<VolumetricMultiSpanAirClearance> evaluateVolumetricColumnAirClearanceAtElevation(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec2 chartPositionMeters,
    double queryFeetElevationMeters, double observerHeightMeters, std::uint32_t& triangleHintInOut) noexcept {
    if (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
        !hasValidSurfaceChartInputs(radiusMeters, chartPositionMeters) || !std::isfinite(queryFeetElevationMeters)) {
        return std::nullopt;
    }
    const surfaceVolumetricTerrain::VolumetricTerrainColumnContext column = sampleVolumetricColumnWithSlopeGradient(
        explorer, *relief.planetaryCells, radiusMeters, chartPositionMeters, triangleHintInOut, &relief);
    if (column.consolidatedSeaIce) {
        return std::nullopt;
    }

    const double boundedHeightMeters = std::max(observerHeightMeters, 0.25);
    const bool hasOpenWaterSurface =
        column.hasWater && !column.consolidatedSeaIce && std::isfinite(column.waterSurfaceElevationMeters);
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

    if (prepared.stratifiedContinuumTileCount == 1U && prepared.stratifiedContinuumTiles[0U] != nullptr) {
        double perimeterBlendWeight = 0.0;
        const auto tileClearance = stratifiedContinuum::evaluateStratifiedTileAirClearance(
            *prepared.stratifiedContinuumTiles[0U], column.surfaceDirectionUnit, queryFeetElevationMeters,
            boundedHeightMeters, 0.0, perimeterBlendWeight);
        if (perimeterBlendWeight >= 0.99) {
            const double floorMeters = hasOpenWaterSurface ? std::max(tileClearance.localFloorElevationMeters,
                                                                      column.waterSurfaceElevationMeters)
                                                           : tileClearance.localFloorElevationMeters;
            const double highestRoofMeters =
                hasOpenWaterSurface
                    ? std::max(tileClearance.highestSolidRoofElevationMeters, column.waterSurfaceElevationMeters)
                    : tileClearance.highestSolidRoofElevationMeters;
            return makeVolumetricAirClearance(floorMeters, tileClearance.localCeilingElevationMeters, highestRoofMeters,
                                              queryFeetElevationMeters, boundedHeightMeters,
                                              tileClearance.isInsideUnobstructedAirGap);
        }
    }

    const bool hasActiveVolumeStack = prepared.geologicalColumnStack != nullptr &&
                                      prepared.geologicalStackRecipe != nullptr &&
                                      prepared.geologicalStackWeight > 1.0e-5;
    const bool hasActiveSculpting = hasActiveVolumeStack || prepared.stratifiedContinuumTileCount > 0U ||
                                    (prepared.hasThreeDimensionalLandArchetype &&
                                     prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5) ||
                                    (prepared.sculptingWeight > 1.0e-6 &&
                                     (prepared.talusWeight > 1.0e-5 || prepared.glacierThicknessMeters > 1.0e-5 ||
                                      prepared.snowThicknessScaleMeters > 1.0e-5));
    if (!hasActiveSculpting) {
        const double bedOrWater = hasOpenWaterSurface
                                      ? std::max(column.solidBedElevationMeters, column.waterSurfaceElevationMeters)
                                      : column.solidBedElevationMeters;
        return makeVolumetricAirClearance(bedOrWater, std::numeric_limits<double>::infinity(), bedOrWater,
                                          queryFeetElevationMeters, boundedHeightMeters);
    }

    const auto sampleDistance = [&](double elevationMeters) noexcept -> double {
        const double signedDistance = surfaceVolumetricTerrain::detail::evaluatePreparedVolumetricSignedDistanceMeters(
            column, prepared, {chartPositionMeters.x, elevationMeters, chartPositionMeters.y});
        return hasOpenWaterSurface ? std::min(signedDistance, elevationMeters - column.waterSurfaceElevationMeters)
                                   : signedDistance;
    };

    double scanBottomMeters = column.solidBedElevationMeters - prepared.activeUndercutExtentMeters - 1.0;
    double scanTopMeters = column.solidBedElevationMeters + prepared.activeOverhangExtentMeters + 1.0;
    for (std::uint8_t index = 0U; index < prepared.stratifiedContinuumTileCount; ++index) {
        if (const auto* tile = prepared.stratifiedContinuumTiles[index]; tile != nullptr && tile->active) {
            scanBottomMeters = std::min(scanBottomMeters, tile->minimumElevationMeters - 1.0);
            scanTopMeters = std::max(scanTopMeters, tile->maximumElevationMeters + 1.0);
        }
    }
    if (hasOpenWaterSurface) {
        scanTopMeters = std::max(scanTopMeters, column.waterSurfaceElevationMeters + 1.0);
    }
    for (int step = 0; step < 8 && sampleDistance(scanBottomMeters) > 0.0; ++step) {
        scanBottomMeters -= 1.0;
    }
    for (int step = 0; step < 8 && sampleDistance(scanTopMeters) <= 0.0; ++step) {
        scanTopMeters += 1.0;
    }
    constexpr double scanStepMeters = 0.25;
    const int stepCount =
        std::clamp(static_cast<int>(std::ceil((scanTopMeters - scanBottomMeters) / scanStepMeters)) + 1, 4, 512);
    std::array<std::pair<double, double>, 16U> airIntervals{};
    std::size_t intervalCount = 0U;
    double previousElevation = scanBottomMeters;
    bool inAir = sampleDistance(previousElevation) > 0.0;
    double activeFloor = scanBottomMeters;
    for (int stepIndex = 1; stepIndex <= stepCount; ++stepIndex) {
        const double currentElevation =
            std::min(scanTopMeters, scanBottomMeters + static_cast<double>(stepIndex) * scanStepMeters);
        const bool currentIsAir = sampleDistance(currentElevation) > 0.0;
        if (!inAir && currentIsAir) {
            activeFloor = bisectVolumetricZeroCrossingMeters(sampleDistance, previousElevation, currentElevation, true);
        } else if (inAir && !currentIsAir && intervalCount < airIntervals.size()) {
            airIntervals[intervalCount++] = {
                activeFloor,
                bisectVolumetricZeroCrossingMeters(sampleDistance, previousElevation, currentElevation, false)};
        }
        inAir = currentIsAir;
        previousElevation = currentElevation;
        if (currentElevation >= scanTopMeters) {
            break;
        }
    }
    if (inAir && intervalCount < airIntervals.size()) {
        airIntervals[intervalCount++] = {activeFloor, std::numeric_limits<double>::infinity()};
    }
    if (intervalCount == 0U) {
        return VolumetricMultiSpanAirClearance{.localFloorElevationMeters = column.solidBedElevationMeters,
                                               .highestSolidRoofElevationMeters = column.solidBedElevationMeters,
                                               .isInsideUnobstructedAirGap = true};
    }

    const double highestRoofMeters = airIntervals[intervalCount - 1U].first;
    std::size_t selectedIndex = intervalCount - 1U;
    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    for (std::size_t index = 0U; index < intervalCount; ++index) {
        const auto [floorMeters, ceilingMeters] = airIntervals[index];
        if (queryFeetElevationMeters >= floorMeters - 0.35 && queryFeetElevationMeters <= ceilingMeters + 0.10) {
            selectedIndex = index;
            break;
        }
        const double intervalDistance = queryFeetElevationMeters < floorMeters
                                            ? (floorMeters - queryFeetElevationMeters)
                                            : (queryFeetElevationMeters - ceilingMeters);
        if (intervalDistance < bestDistanceMeters && intervalDistance <= 1.25) {
            bestDistanceMeters = intervalDistance;
            selectedIndex = index;
        }
    }
    const auto [selectedFloor, selectedCeiling] = airIntervals[selectedIndex];
    return makeVolumetricAirClearance(selectedFloor, selectedCeiling, highestRoofMeters, queryFeetElevationMeters,
                                      boundedHeightMeters);
}

std::optional<VolumetricMultiSpanAirClearance> evaluateVolumetricFootprintAirClearanceAtElevation(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec2 centerChartMeters,
    double queryFeetElevationMeters, double observerHeightMeters) noexcept {
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const auto centerClearance =
        evaluateVolumetricColumnAirClearanceAtElevation(explorer, relief, radiusMeters, centerChartMeters,
                                                        queryFeetElevationMeters, observerHeightMeters, triangleHint);
    if (!centerClearance.has_value()) {
        return std::nullopt;
    }

    VolumetricMultiSpanAirClearance aggregated = *centerClearance;
    const double reach = surfaceFootprintReachMeters;
    const double diagonal = reach * 0.70710678118654752440;
    const std::array<glm::dvec2, 8U> perimeterOffsets{{
        {reach, 0.0},
        {-reach, 0.0},
        {0.0, reach},
        {0.0, -reach},
        {diagonal, diagonal},
        {-diagonal, diagonal},
        {diagonal, -diagonal},
        {-diagonal, -diagonal},
    }};
    for (const glm::dvec2& offset : perimeterOffsets) {
        const auto probe = evaluateVolumetricColumnAirClearanceAtElevation(
            explorer, relief, radiusMeters, centerChartMeters + offset, queryFeetElevationMeters, observerHeightMeters,
            triangleHint);
        if (!probe.has_value()) {
            return std::nullopt;
        }
        aggregated.highestSolidRoofElevationMeters =
            std::max(aggregated.highestSolidRoofElevationMeters, probe->highestSolidRoofElevationMeters);
        if (centerClearance->isBelowHighestRoof &&
            (!probe->isInsideUnobstructedAirGap ||
             probe->localFloorElevationMeters > centerClearance->localFloorElevationMeters + 1.25)) {
            aggregated.isInsideUnobstructedAirGap = false;
            continue;
        }
        aggregated.localFloorElevationMeters =
            std::max(aggregated.localFloorElevationMeters, probe->localFloorElevationMeters);
        if (probe->hasLocalCeiling && probe->localCeilingElevationMeters > aggregated.localFloorElevationMeters) {
            aggregated.localCeilingElevationMeters =
                std::min(aggregated.localCeilingElevationMeters, probe->localCeilingElevationMeters);
            aggregated.hasLocalCeiling = true;
            aggregated.isBelowHighestRoof =
                aggregated.isBelowHighestRoof ||
                aggregated.localCeilingElevationMeters < aggregated.highestSolidRoofElevationMeters - 1.0e-3;
        }
    }
    if (aggregated.hasLocalCeiling && aggregated.localCeilingElevationMeters - aggregated.localFloorElevationMeters <
                                          std::max(observerHeightMeters, 0.25) - 1.0e-6) {
        aggregated.isInsideUnobstructedAirGap = false;
    }
    return aggregated;
}

} // namespace derivean::engine::surfaceExplorer::detail
