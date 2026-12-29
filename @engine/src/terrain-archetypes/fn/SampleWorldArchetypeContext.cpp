#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/ApplyRawHydrosphereSurfaceOverlay.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDirectColumnAttributeInterpolation.hpp"
#include "terrain-archetypes/fn/InternalDirectLiveReliefDeltas.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

WorldArchetypeContext sampleWorldArchetypeContextFromPlanetaryReliefDirect(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const core::Vector3Double& surfaceDirectionUnit,
    double planetRadiusMeters, std::uint32_t& delaunayTriangleHintInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const surfaceExplorer::SurfaceRelief* liveRelief, const LiveArchetypeEvents& liveEvents) noexcept {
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

    const glm::dvec3 glmDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ};
    const surfaceExplorer::LocatedPlanetaryDelaunayTriangle located =
        surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(planetary, glmDirectionUnit, delaunayTriangleHintInOut,
                                                                 false, singleTriangleRegion);

    const std::array<std::uint32_t, 3U> vertexCellIndices =
        planetary.interpolateDelaunay
            ? located.vertexCellIndices
            : std::array<std::uint32_t, 3U>{located.nearestCellIndex, located.nearestCellIndex,
                                            located.nearestCellIndex};
    const std::array<double, 3U> barycentricWeights =
        planetary.interpolateDelaunay ? located.barycentricWeights : std::array<double, 3U>{1.0, 0.0, 0.0};

    context.columnIndex = located.nearestCellIndex;

    double solidElevationMeters = planetary.interpolateDelaunay
                                      ? (barycentricWeights[0U] * located.vertexElevations[0U] +
                                         barycentricWeights[1U] * located.vertexElevations[1U] +
                                         barycentricWeights[2U] * located.vertexElevations[2U])
                                      : planetary.cellElevationsMeters[located.nearestCellIndex];
    solidElevationMeters = detail::sanitizeFiniteDouble(solidElevationMeters, 0.0);

    const double rawTemperatureKelvin =
        planetary.interpolateDelaunay
            ? static_cast<double>(located.surfaceTemperatureKelvin)
            : (located.nearestCellIndex < planetary.cellSurfaceTemperaturesKelvin.size()
                   ? static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[located.nearestCellIndex])
                   : 0.0);
    context.surfaceTemperatureKelvin = (std::isfinite(rawTemperatureKelvin) && rawTemperatureKelvin > 0.0)
                                           ? rawTemperatureKelvin
                                           : defaultSurfaceTemperatureKelvin;

    const double rawLiquidFraction =
        planetary.interpolateDelaunay
            ? static_cast<double>(located.liquidMassFraction)
            : (located.nearestCellIndex < planetary.cellLiquidMassFractions.size()
                   ? static_cast<double>(planetary.cellLiquidMassFractions[located.nearestCellIndex])
                   : 0.0);
    context.surfaceLiquidFraction = detail::sanitizeClampedUnitDouble(rawLiquidFraction);

    if (planetary.hasPlasticDamage) {
        const double interpolatedDamage =
            planetary.interpolateDelaunay ? (barycentricWeights[0U] * located.vertexDamages[0U] +
                                             barycentricWeights[1U] * located.vertexDamages[1U] +
                                             barycentricWeights[2U] * located.vertexDamages[2U])
                                          : static_cast<double>(planetary.cellPlasticDamages[located.nearestCellIndex]);
        context.brittleDamage = detail::sanitizeClampedUnitDouble(interpolatedDamage);
    }
    if (planetary.cellSlopeMagnitudes.size() == planetary.cellElevationsMeters.size()) {
        const double interpolatedSlope =
            planetary.interpolateDelaunay
                ? (barycentricWeights[0U] * located.vertexSlopes[0U] +
                   barycentricWeights[1U] * located.vertexSlopes[1U] +
                   barycentricWeights[2U] * located.vertexSlopes[2U])
                : static_cast<double>(planetary.cellSlopeMagnitudes[located.nearestCellIndex]);
        context.localSlopeGradient = detail::sanitizeNonNegativeDouble(interpolatedSlope);
    }

    detail::populateInterpolatedDirectColumnScalars(planetary, vertexCellIndices, barycentricWeights, context);

    // Authoritative @simulation macro/mesoscale impact crater elevation deltas (zero procedural optics).
    if (planetary.hasImpactCraters && planetary.grid && planetary.impactCatalog && planetary.impactSpatialIndex) {
        surfaceExplorer::applyAuthoritativeImpactCraterOverlay(
            *planetary.grid, *planetary.impactCatalog, *planetary.impactSpatialIndex, unitDirection,
            located.nearestCellIndex, solidElevationMeters, nullptr, nullptr, regionalImpactCraters, &vertexCellIndices,
            &barycentricWeights);
    }

    // Pure raw SCVT hydrosphere: equipotential wet basin, water depth, JONSWAP wave fields, Archimedes freeboard.
    if (planetary.hasAuthoritativeSurfaceWater) {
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
                                                        const LiveArchetypeEvents& liveEvents) noexcept {
    if (relief.planetaryCells && surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        return sampleWorldArchetypeContextFromPlanetaryReliefDirect(*relief.planetaryCells, surfaceDirectionUnit,
                                                                    planetRadiusMeters, delaunayTriangleHintInOut,
                                                                    nullptr, nullptr, &relief, liveEvents);
    }

    WorldArchetypeContext context = buildWorldArchetypeContextFromSurfaceVoxelColumn(
        relief.reference, surfaceDirectionUnit, planetRadiusMeters, nullptr, liveEvents);
    context.sourceRevision = relief.sourceMatterRevision;
    context.waterSurfaceReferenceElevationMeters = context.elevationMeters;
    return context;
}

} // namespace derivean::engine::terrainArchetypes
