#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/ApplyRawHydrosphereSurfaceOverlay.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDirectColumnAttributeInterpolation.hpp"
#include "terrain-archetypes/fn/InternalDirectColumnTriangleCacheHelpers.hpp"
#include "terrain-archetypes/fn/InternalDirectLiveReliefDeltas.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {
namespace {

struct DirectDelaunayLocationResult {
    std::uint32_t nearestCellIndex = 0U;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
};

[[nodiscard]] DirectDelaunayLocationResult locateDirectDelaunayBarycentric(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const core::Vector3Double& unitDirection,
    std::uint32_t& delaunayTriangleHintInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion) noexcept {
    if (singleTriangleRegion != nullptr && singleTriangleRegion->valid) {
        const double signedVolumeZero = core::computeDotProduct(unitDirection, singleTriangleRegion->edgeNormalZero);
        const double signedVolumeOne = core::computeDotProduct(unitDirection, singleTriangleRegion->edgeNormalOne);
        const double signedVolumeTwo = core::computeDotProduct(unitDirection, singleTriangleRegion->edgeNormalTwo);
        if (signedVolumeZero >= -1.0e-13 && signedVolumeOne >= -1.0e-13 && signedVolumeTwo >= -1.0e-13) {
            const double clampedWeightZero = std::max(0.0, signedVolumeOne);
            const double clampedWeightOne = std::max(0.0, signedVolumeTwo);
            const double clampedWeightTwo = std::max(0.0, signedVolumeZero);
            const double weightSum = clampedWeightZero + clampedWeightOne + clampedWeightTwo;
            const double inverseWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;
            delaunayTriangleHintInOut = singleTriangleRegion->triangleIndex;
            return DirectDelaunayLocationResult{
                .nearestCellIndex = singleTriangleRegion->nearestCellIndex,
                .vertexCellIndices = singleTriangleRegion->vertexCellIndices,
                .barycentricWeights = {clampedWeightZero * inverseWeightSum, clampedWeightOne * inverseWeightSum,
                                       clampedWeightTwo * inverseWeightSum},
            };
        }
    }

    const auto located = world::voronoiSphere::locateDelaunayBarycentricWithHint(*planetary.grid, unitDirection,
                                                                                 delaunayTriangleHintInOut);
    return DirectDelaunayLocationResult{
        .nearestCellIndex = located.nearestCellIndex,
        .vertexCellIndices = located.vertexCellIndices,
        .barycentricWeights = located.barycentricWeights,
    };
}

} // namespace

WorldArchetypeContext sampleWorldArchetypeContextFromPlanetaryReliefDirect(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const core::Vector3Double& surfaceDirectionUnit,
    double planetRadiusMeters, std::uint32_t& delaunayTriangleHintInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const surfaceExplorer::SurfaceRelief* liveRelief, const LiveArchetypeEvents& liveEvents,
    DirectColumnTriangleCache* triangleCache) noexcept {
    WorldArchetypeContext context{};
    const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(surfaceDirectionUnit);
    const double resolvedRadiusMeters =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0)
            ? planetRadiusMeters
            : (planetary.referenceRadiusMeters > 0.0 ? planetary.referenceRadiusMeters : defaultPlanetRadiusMeters);

    context.unitDirection = unitDirection;
    context.planetRadiusMeters = resolvedRadiusMeters;
    context.planetSeed = planetary.planetSeed;
    context.sourceRevision = (liveRelief != nullptr && liveRelief->sourceMatterRevision != 0U)
                                 ? liveRelief->sourceMatterRevision
                                 : planetary.sourceMatterRevision;

    if (!surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary)) {
        context.worldPositionMeters = core::scaleVector(unitDirection, resolvedRadiusMeters);
        return applyLiveArchetypeEvents(context, liveEvents);
    }

    const DirectDelaunayLocationResult located =
        locateDirectDelaunayBarycentric(planetary, unitDirection, delaunayTriangleHintInOut, singleTriangleRegion);

    const std::array<std::uint32_t, 3U> vertexCellIndices =
        planetary.interpolateDelaunay
            ? located.vertexCellIndices
            : std::array<std::uint32_t, 3U>{located.nearestCellIndex, located.nearestCellIndex,
                                            located.nearestCellIndex};
    const std::array<double, 3U> barycentricWeights =
        planetary.interpolateDelaunay ? located.barycentricWeights : std::array<double, 3U>{1.0, 0.0, 0.0};
    context.columnIndex = located.nearestCellIndex;

    DirectColumnTriangleCache::CachedTriangleEntry transientEntry{};
    const DirectColumnTriangleCache::CachedTriangleEntry& triangleEntry =
        triangleCache != nullptr
            ? detail::acquireDirectColumnTriangleEntry(*triangleCache, planetary, vertexCellIndices,
                                                       resolvedRadiusMeters)
            : (transientEntry =
                   detail::buildDirectColumnTriangleEntry(planetary, vertexCellIndices, resolvedRadiusMeters));

    const double firstWeight = barycentricWeights[0U];
    const double secondWeight = barycentricWeights[1U];
    const double thirdWeight = barycentricWeights[2U];

    double solidElevationMeters = planetary.interpolateDelaunay
                                      ? (firstWeight * triangleEntry.vertexElevationsMeters[0U] +
                                         secondWeight * triangleEntry.vertexElevationsMeters[1U] +
                                         thirdWeight * triangleEntry.vertexElevationsMeters[2U])
                                      : triangleEntry.vertexElevationsMeters[0U];
    solidElevationMeters = detail::sanitizeFiniteDouble(solidElevationMeters, 0.0);

    const double rawTemperatureKelvin =
        triangleEntry.hasTemperatures
            ? (planetary.interpolateDelaunay
                   ? static_cast<double>(static_cast<float>(firstWeight * triangleEntry.vertexTemperaturesKelvin[0U] +
                                                            secondWeight * triangleEntry.vertexTemperaturesKelvin[1U] +
                                                            thirdWeight * triangleEntry.vertexTemperaturesKelvin[2U]))
                   : triangleEntry.vertexTemperaturesKelvin[0U])
            : 0.0;
    context.surfaceTemperatureKelvin = (std::isfinite(rawTemperatureKelvin) && rawTemperatureKelvin > 0.0)
                                           ? rawTemperatureKelvin
                                           : defaultSurfaceTemperatureKelvin;

    const double rawLiquidFraction =
        triangleEntry.hasLiquidFractions
            ? (planetary.interpolateDelaunay ? static_cast<double>(static_cast<float>(std::clamp(
                                                   firstWeight * triangleEntry.vertexLiquidFractions[0U] +
                                                       secondWeight * triangleEntry.vertexLiquidFractions[1U] +
                                                       thirdWeight * triangleEntry.vertexLiquidFractions[2U],
                                                   0.0, 1.0)))
                                             : triangleEntry.vertexLiquidFractions[0U])
            : 0.0;
    context.surfaceLiquidFraction = detail::sanitizeClampedUnitDouble(rawLiquidFraction);

    if (triangleEntry.hasDamages) {
        const double interpolatedDamage =
            planetary.interpolateDelaunay
                ? (firstWeight * triangleEntry.vertexDamages[0U] + secondWeight * triangleEntry.vertexDamages[1U] +
                   thirdWeight * triangleEntry.vertexDamages[2U])
                : triangleEntry.vertexDamages[0U];
        context.brittleDamage = detail::sanitizeClampedUnitDouble(interpolatedDamage);
    }
    if (triangleEntry.hasSlopes) {
        const double interpolatedSlope =
            planetary.interpolateDelaunay
                ? (firstWeight * triangleEntry.vertexSlopes[0U] + secondWeight * triangleEntry.vertexSlopes[1U] +
                   thirdWeight * triangleEntry.vertexSlopes[2U])
                : triangleEntry.vertexSlopes[0U];
        context.localSlopeGradient = detail::sanitizeNonNegativeDouble(interpolatedSlope);
    }

    detail::populateDirectColumnScalarsFromCachedEntry(triangleEntry, barycentricWeights, context);

    // Authoritative @simulation macro/mesoscale impact crater elevation deltas (zero procedural optics).
    if (planetary.hasImpactCraters && planetary.grid && planetary.impactCatalog && planetary.impactSpatialIndex) {
        surfaceExplorer::applyAuthoritativeImpactCraterOverlay(
            *planetary.grid, *planetary.impactCatalog, *planetary.impactSpatialIndex, unitDirection,
            located.nearestCellIndex, solidElevationMeters, nullptr, nullptr, regionalImpactCraters, &vertexCellIndices,
            &barycentricWeights);
    }

    // Pure raw SCVT hydrosphere: equipotential wet basin, water depth, JONSWAP wave fields, Archimedes freeboard.
    if (triangleEntry.hasAnyWetCorner) {
        double surfaceElevationWithWaterMeters = solidElevationMeters;
        surfaceExplorer::OceanAndSeaIceSurfaceDecomposition oceanDecomposition{};
        surfaceExplorer::applyRawHydrosphereSurfaceOverlay(
            planetary.hydrosphere, vertexCellIndices, barycentricWeights, context.surfaceTemperatureKelvin,
            surfaceElevationWithWaterMeters, nullptr, &oceanDecomposition, nullptr);
        context.hasNearbyWaterSurface = oceanDecomposition.hasNearbyWaterSurface;
        context.waterSurfaceReferenceElevationMeters = oceanDecomposition.hasNearbyWaterSurface
                                                           ? oceanDecomposition.waterSurfaceReferenceElevationMeters
                                                           : solidElevationMeters;
        if (oceanDecomposition.hasWater) {
            context.hasWater = true;
            context.waterDepthMeters = detail::sanitizeNonNegativeDouble(oceanDecomposition.effectiveWaterDepthMeters);
            context.surfaceIceFraction =
                detail::sanitizeClampedUnitDouble(static_cast<double>(oceanDecomposition.seaIceConcentrationFraction));
            context.seaIceBlendWeight = static_cast<float>(
                detail::sanitizeClampedUnitDouble(static_cast<double>(oceanDecomposition.seaIceBlendWeight)));
            context.seaIceFreeboardDeltaMeters =
                detail::sanitizeNonNegativeDouble(oceanDecomposition.seaIceFreeboardDeltaMeters);
            context.oceanSignificantWaveHeightMeters = static_cast<float>(detail::sanitizeNonNegativeDouble(
                static_cast<double>(oceanDecomposition.oceanSignificantWaveHeightMeters)));
            context.oceanPeakWavePeriodSeconds = static_cast<float>(
                detail::sanitizeNonNegativeDouble(static_cast<double>(oceanDecomposition.oceanPeakWavePeriodSeconds)));
            context.oceanDominantWaveDirectionUnit = {
                static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.x),
                static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.y),
                static_cast<double>(oceanDecomposition.oceanDominantWaveDirectionUnit.z),
            };
            context.snowMassKilogramsPerSquareMeter = 0.0;
        }
    } else {
        context.waterSurfaceReferenceElevationMeters = solidElevationMeters;
    }

    // Clean DayTime live deltas: SWE water/magma patch, live bolide craters, and live seismic edits.
    if (liveRelief != nullptr) {
        const glm::dvec3 glmDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
        if (liveRelief->localFlow && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow)) {
            detail::applyDirectLocalSurfaceFlowDeltas(*liveRelief->localFlow, glmDirectionUnit, solidElevationMeters,
                                                      context);
        }
        detail::applyDirectLiveSurfaceEditLedgers(*liveRelief, glmDirectionUnit, solidElevationMeters, context);
    }

    context.elevationMeters = solidElevationMeters;
    context.solidSeabedElevationMeters = solidElevationMeters;
    context.worldPositionMeters = core::scaleVector(unitDirection, resolvedRadiusMeters + solidElevationMeters);
    return applyLiveArchetypeEvents(context, liveEvents);
}

WorldArchetypeContext sampleWorldArchetypeContextDirect(const surfaceExplorer::SurfaceRelief& relief,
                                                        const core::Vector3Double& surfaceDirectionUnit,
                                                        double planetRadiusMeters,
                                                        std::uint32_t& delaunayTriangleHintInOut,
                                                        const LiveArchetypeEvents& liveEvents,
                                                        DirectColumnTriangleCache* triangleCache) noexcept {
    if (relief.planetaryCells && surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        return sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            *relief.planetaryCells, surfaceDirectionUnit, planetRadiusMeters, delaunayTriangleHintInOut, nullptr,
            nullptr, &relief, liveEvents, triangleCache);
    }

    WorldArchetypeContext context = buildWorldArchetypeContextFromSurfaceVoxelColumn(
        relief.reference, surfaceDirectionUnit, planetRadiusMeters, nullptr, liveEvents);
    context.sourceRevision = relief.sourceMatterRevision;
    context.waterSurfaceReferenceElevationMeters = context.elevationMeters;
    return context;
}

} // namespace derivean::engine::terrainArchetypes
