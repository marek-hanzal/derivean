#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {
namespace detail {

bool isUniformFlatReferenceRelief(const SurfaceRelief& relief) noexcept {
    return (!relief.planetaryCells || !hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) &&
           !hasAnyActiveSurfaceReliefOverlay(relief);
}

glm::dvec3 computeSurfaceCornerDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                         glm::ivec2 cornerGrid) noexcept {
    if (!std::isfinite(radiusMeters) || !(radiusMeters > 0.0)) {
        return glm::normalize(explorer.up);
    }
    const glm::dvec2 slope = (glm::dvec2(cornerGrid) / static_cast<double>(surfaceCellsPerMeter)) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

double sampleContinuousSurfaceCornerMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief, glm::ivec2 cornerGrid,
    std::uint32_t& triangleHintInOut,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions) noexcept {
    const glm::dvec3 direction = computeSurfaceCornerDirection(explorer, radiusMeters, cornerGrid);
    double elevationMeters = 0.0;
    static_cast<void>(sampleSurfaceReliefWithHint(relief, direction, triangleHintInOut, &elevationMeters,
                                                  cascadeOptions, nullptr, true));
    if (relief.liveMesoElevation != nullptr) {
        double liveMesoDeltaMeters = 0.0;
        if (relief.liveMesoElevation->sampleElevationDeltaAtDirectionMeters(direction, liveMesoDeltaMeters) &&
            std::isfinite(liveMesoDeltaMeters)) {
            elevationMeters += liveMesoDeltaMeters;
        }
    }
    return static_cast<double>(static_cast<float>(elevationMeters));
}

double evaluateContinuousSurfaceElevationMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief, glm::dvec2 chartPositionMeters,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions) noexcept {
    if (isUniformFlatReferenceRelief(relief)) {
        return static_cast<double>(static_cast<float>(surfaceVoxelColumnElevationMeters(relief.reference)));
    }
    if (!hasValidSurfaceChartInputs(radiusMeters, chartPositionMeters)) {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const glm::dvec3 fallbackDirection = glm::normalize(explorer.up);
        double elevationMeters = 0.0;
        static_cast<void>(sampleSurfaceReliefWithHint(relief, fallbackDirection, triangleHint, &elevationMeters,
                                                      cascadeOptions, nullptr, true));
        if (relief.liveMesoElevation != nullptr) {
            double liveMesoDeltaMeters = 0.0;
            if (relief.liveMesoElevation->sampleElevationDeltaAtDirectionMeters(fallbackDirection,
                                                                                liveMesoDeltaMeters) &&
                std::isfinite(liveMesoDeltaMeters)) {
                elevationMeters += liveMesoDeltaMeters;
            }
        }
        return static_cast<double>(static_cast<float>(elevationMeters));
    }

    const double scale = static_cast<double>(surfaceCellsPerMeter);
    const double scaledEast = chartPositionMeters.x * scale;
    const double scaledSouth = chartPositionMeters.y * scale;
    const double floorEast = std::floor(scaledEast);
    const double floorSouth = std::floor(scaledSouth);
    const int cellEast = static_cast<int>(floorEast);
    const int cellSouth = static_cast<int>(floorSouth);
    const double fractionEast = std::clamp(scaledEast - floorEast, 0.0, 1.0);
    const double fractionSouth = std::clamp(scaledSouth - floorSouth, 0.0, 1.0);

    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const double northEastMeters = sampleContinuousSurfaceCornerMeters(
        explorer, radiusMeters, relief, {cellEast + 1, cellSouth}, triangleHint, cascadeOptions);
    const double southWestMeters = sampleContinuousSurfaceCornerMeters(
        explorer, radiusMeters, relief, {cellEast, cellSouth + 1}, triangleHint, cascadeOptions);
    if (fractionEast + fractionSouth <= 1.0) {
        const double northWestMeters = sampleContinuousSurfaceCornerMeters(
            explorer, radiusMeters, relief, {cellEast, cellSouth}, triangleHint, cascadeOptions);
        return northWestMeters + fractionEast * (northEastMeters - northWestMeters) +
               fractionSouth * (southWestMeters - northWestMeters);
    }
    const double southEastMeters = sampleContinuousSurfaceCornerMeters(
        explorer, radiusMeters, relief, {cellEast + 1, cellSouth + 1}, triangleHint, cascadeOptions);
    return southEastMeters + (1.0 - fractionEast) * (southWestMeters - southEastMeters) +
           (1.0 - fractionSouth) * (northEastMeters - southEastMeters);
}

} // namespace detail

glm::dvec3 surfaceGroundDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    if (!detail::hasValidSurfaceChartInputs(radiusMeters, explorer.chartMeters)) {
        return glm::normalize(explorer.up);
    }
    const glm::dvec2 slope = explorer.chartMeters / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

namespace detail {

std::optional<double> evaluatePlanetaryArchetypeGroundElevationMeters(const SurfaceExplorer& explorer,
                                                                      double radiusMeters, const SurfaceRelief& relief,
                                                                      glm::dvec2 chartPositionMeters) noexcept {
    if (!isPlanetarySurfaceTerrainEligible(&relief) ||
        !detail::hasValidSurfaceChartInputs(radiusMeters, chartPositionMeters)) {
        return std::nullopt;
    }
    using namespace terrainArchetypes;
    const glm::dvec2 slope = chartPositionMeters / radiusMeters;
    const glm::dvec3 worldDirection = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
    const core::Vector3Double unitDirection{worldDirection.x, worldDirection.y, worldDirection.z};
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    thread_local DirectColumnTriangleCache localTriangleCache{};
    ++localTriangleCache.generation;
    const LiveArchetypeEvents liveEvents{};
    const WorldArchetypeContext context = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        *relief.planetaryCells, unitDirection, radiusMeters, triangleHint, nullptr, nullptr, &relief, liveEvents,
        &localTriangleCache);
    if (context.surfaceIceFraction >= surfaceConsolidatedSeaIceThreshold) {
        return std::nullopt;
    }
    constexpr ArchetypeDebugSettings solidSettings{};
    const multiscaleField::MultiscaleFieldContext multiscaleContext = evaluateWorldArchetypeMultiscaleField(context);
    const RegionalArchetypeWeights weights =
        evaluateRegionalArchetype(context, multiscaleContext, solidSettings, false);
    const auto* stratigraphyState = relief.planetaryCells->processFields.sourceColumns
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
        context.unitDirection, context, weights, 1.0, canonicalSurfaceBaseElevationFilterWidthMeters, nullptr, nullptr,
        stratigraphyState, false, &multiscaleContext);
    if (!elevationSample.valid) {
        return std::nullopt;
    }
    double topElevationMeters = elevationSample.solidBedElevationMeters;
    if (relief.liveMesoElevation != nullptr && !context.hasLiveDepositedMaterialOverride) {
        double liveMesoDeltaMeters = 0.0;
        if (relief.liveMesoElevation->sampleElevationDeltaAtDirectionMeters(worldDirection, liveMesoDeltaMeters) &&
            std::isfinite(liveMesoDeltaMeters)) {
            topElevationMeters += liveMesoDeltaMeters;
        }
    }
    if (context.hasWater && context.waterDepthMeters > 0.0 &&
        std::isfinite(context.waterSurfaceReferenceElevationMeters)) {
        topElevationMeters = std::max(topElevationMeters, context.waterSurfaceReferenceElevationMeters);
    }
    return std::isfinite(topElevationMeters) ? std::optional<double>{topElevationMeters} : std::nullopt;
}

} // namespace detail

double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                const SurfaceRelief* relief) noexcept {
    if (relief == nullptr) {
        return 0.0;
    }
    if (const auto archetypeGroundMeters = detail::evaluatePlanetaryArchetypeGroundElevationMeters(
            explorer, radiusMeters, *relief, explorer.chartMeters)) {
        return *archetypeGroundMeters;
    }
    return detail::evaluateContinuousSurfaceElevationMeters(explorer, radiusMeters, *relief, explorer.chartMeters);
}

} // namespace derivean::engine::surfaceExplorer
