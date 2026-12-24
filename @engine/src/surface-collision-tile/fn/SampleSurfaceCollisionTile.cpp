#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr int tileWidthCells = detail::surfaceCollisionTileWidth;
constexpr int verticesPerSide = detail::surfaceCollisionTileVerticesPerSide;
constexpr double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);
constexpr double uniformCornerShortcutToleranceMeters = 1.0e-6;
constexpr double minimumUniformShortcutPlanetRadiusMeters = 1.0e5;

[[nodiscard]] glm::dvec3 computeCollisionCornerDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                                         glm::ivec2 cornerCell) noexcept {
    const glm::dvec2 slope = (glm::dvec2(cornerCell) * inverseCellsPerMeter) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

[[nodiscard]] std::optional<float> findUniformPlanetaryElevationMeters(const SurfaceExplorer& explorer,
                                                                       const PlanetarySurfaceRelief& planetary,
                                                                       double radiusMeters,
                                                                       glm::ivec2 minimumCell) noexcept {
    if (!planetary.interpolateDelaunay || planetary.hasSurfaceGaps || planetary.hasImpactCraters ||
        planetary.hasSolidifiedBasaltCrust || planetary.hasAuthoritativeSurfaceWater ||
        planetary.hasAuthoritativeSeaIce ||
        (planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms) ||
        radiusMeters < minimumUniformShortcutPlanetRadiusMeters) {
        return std::nullopt;
    }
    const std::array<glm::dvec3, 4U> corners{
        computeCollisionCornerDirection(explorer, radiusMeters, minimumCell),
        computeCollisionCornerDirection(explorer, radiusMeters, minimumCell + glm::ivec2{tileWidthCells, 0}),
        computeCollisionCornerDirection(explorer, radiusMeters, minimumCell + glm::ivec2{0, tileWidthCells}),
        computeCollisionCornerDirection(explorer, radiusMeters,
                                        minimumCell + glm::ivec2{tileWidthCells, tileWidthCells}),
    };
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double firstElevationMeters = 0.0;
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), triangleHint,
                                                            &firstElevationMeters, nullptr, nullptr, true);
    double minimumElevationMeters = firstElevationMeters;
    double maximumElevationMeters = firstElevationMeters;
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevationMeters = 0.0;
        const auto sample = samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], triangleHint,
                                                           &cornerElevationMeters, nullptr, nullptr, true);
        if (sample.triangleIndex != firstSample.triangleIndex) {
            return std::nullopt;
        }
        minimumElevationMeters = std::min(minimumElevationMeters, cornerElevationMeters);
        maximumElevationMeters = std::max(maximumElevationMeters, cornerElevationMeters);
    }
    // Convex spherical Delaunay triangle with linear barycentric interpolation bounds interior elevations tightly.
    if (maximumElevationMeters - minimumElevationMeters <= uniformCornerShortcutToleranceMeters) {
        return static_cast<float>(0.5 * (minimumElevationMeters + maximumElevationMeters));
    }
    return std::nullopt;
}

} // namespace

namespace detail {

DynamicCollisionOverlayOverlap detectDynamicCollisionOverlayOverlap(const SurfaceRelief& relief,
                                                                    const SurfaceExplorer& explorer,
                                                                    double radiusMeters, glm::dvec2 minimumChartMeters,
                                                                    glm::dvec2 maximumChartMeters) noexcept {
    return DynamicCollisionOverlayOverlap{
        .touchesLocalFlow = relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
                            chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                                               minimumChartMeters, maximumChartMeters),
        .touchesLiveBolideCraters =
            relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
            surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief.liveBolideCraters, explorer, radiusMeters,
                                                                minimumChartMeters, maximumChartMeters),
        .touchesLiveSeismicEdits =
            relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
            seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief.liveSeismicEdits, explorer, radiusMeters,
                                                                 minimumChartMeters, maximumChartMeters),
    };
}

double sampleSurfaceCollisionCornerElevationMeters(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::ivec2 cornerCell, bool touchesDynamicOverlay, std::uint32_t& triangleHintInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const SingleDelaunayTriangleRegion* singleTriangle) noexcept {
    const glm::dvec3 direction = computeCollisionCornerDirection(explorer, radiusMeters, cornerCell);
    double elevationMeters = 0.0;
    if (touchesDynamicOverlay) {
        static_cast<void>(sampleSurfaceReliefWithHint(relief, direction, triangleHintInOut, &elevationMeters, nullptr,
                                                      regionalImpactCraters, true, singleTriangle));
    } else {
        static_cast<void>(samplePlanetarySurfaceWithHint(planetary, direction, triangleHintInOut, &elevationMeters,
                                                         nullptr, regionalImpactCraters, true, singleTriangle));
    }
    return elevationMeters;
}

} // namespace detail

SurfaceCollisionTile readSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    if (relief == nullptr) {
        return 0.0f;
    }
    const glm::dvec2 tileMinimumMeters = glm::dvec2(minimumCell) * inverseCellsPerMeter;
    const glm::dvec2 tileMaximumMeters =
        glm::dvec2(minimumCell + glm::ivec2{tileWidthCells, tileWidthCells}) * inverseCellsPerMeter;
    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters);

    detail::SurfaceCollisionTileElevations elevations{};
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        if (!overlap.touchesLocalFlow && !overlap.touchesLiveBolideCraters && !overlap.touchesLiveSeismicEdits) {
            return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference));
        }
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        for (int southOffset = 0; southOffset < verticesPerSide; ++southOffset) {
            for (int eastOffset = 0; eastOffset < verticesPerSide; ++eastOffset) {
                const glm::dvec3 direction = computeCollisionCornerDirection(
                    explorer, radiusMeters, minimumCell + glm::ivec2{eastOffset, southOffset});
                double elevationMeters = 0.0;
                static_cast<void>(sampleSurfaceReliefWithHint(*relief, direction, triangleHint, &elevationMeters,
                                                              nullptr, nullptr, true));
                minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
                maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
                elevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                    static_cast<float>(elevationMeters);
            }
        }
        return detail::finalizeSurfaceCollisionTile(elevations, minimumElevationMeters, maximumElevationMeters);
    }

    const auto& planetary = *relief->planetaryCells;
    // Keep Jolt collision 1:1 with rendered basalt magma-ocean crust relief even outside the 256 m local flow patch.
    const bool tileTouchesDynamicOverlay = overlap.touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                           overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits;
    if (!tileTouchesDynamicOverlay) {
        if (const auto uniformElevation =
                findUniformPlanetaryElevationMeters(explorer, planetary, radiusMeters, minimumCell)) {
            return *uniformElevation;
        }
    }

    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters = nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid) ? sharedSingleTriangle : nullptr;
    SingleDelaunayTriangleRegion localSingleTriangle{};
    if (sharedRegionalCraters != nullptr && sharedRegionalCraters->valid) {
        activeRegionalCraters = sharedRegionalCraters;
    } else {
        thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
        prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters,
                                        regionalImpactCraters, &triangleHint,
                                        activeSingleTriangle == nullptr ? &localSingleTriangle : nullptr);
        activeRegionalCraters = regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        if (activeSingleTriangle == nullptr && localSingleTriangle.valid) {
            activeSingleTriangle = &localSingleTriangle;
        }
    }

    for (int southOffset = 0; southOffset < verticesPerSide; ++southOffset) {
        for (int eastOffset = 0; eastOffset < verticesPerSide; ++eastOffset) {
            const double elevationMeters = detail::sampleSurfaceCollisionCornerElevationMeters(
                explorer, *relief, planetary, radiusMeters, minimumCell + glm::ivec2{eastOffset, southOffset},
                tileTouchesDynamicOverlay, triangleHint, activeRegionalCraters, activeSingleTriangle);
            minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
            elevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                static_cast<float>(elevationMeters);
        }
    }
    return detail::finalizeSurfaceCollisionTile(elevations, minimumElevationMeters, maximumElevationMeters);
}

} // namespace derivean::engine::surfaceExplorer
