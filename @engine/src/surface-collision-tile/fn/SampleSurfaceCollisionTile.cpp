#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr int width = detail::surfaceCollisionTileWidth;

[[nodiscard]] std::optional<SurfaceVoxelColumn> findUniformPlanetaryColumn(const SurfaceExplorer& explorer,
                                                                           const PlanetarySurfaceRelief& planetary,
                                                                           double radiusMeters,
                                                                           glm::ivec2 minimumCell) noexcept {
    if (planetary.isUniformElevation) {
        return planetary.cellColumns.front();
    }
    if (planetary.hasSurfaceGaps || planetary.hasImpactCraters || planetary.hasSolidifiedBasaltCrust ||
        planetary.hasAuthoritativeSeaIce ||
        (planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms)) {
        return std::nullopt;
    }
    const auto worldCorner = [&](int east, int south) {
        const auto chart = glm::dvec2(minimumCell + glm::ivec2{east, south}) / (radiusMeters * surfaceCellsPerMeter);
        return glm::normalize(surfaceDirectionToWorld(explorer, {chart.x, 1.0, chart.y}));
    };
    const std::array corners{worldCorner(-1, -1), worldCorner(width + 1, -1), worldCorner(-1, width + 1),
                             worldCorner(width + 1, width + 1)};
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double firstElevation = 0.0;
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), triangleHint, &firstElevation);
    double minimumElevation = firstElevation;
    double maximumElevation = firstElevation;
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevation = 0.0;
        const auto sample =
            samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], triangleHint, &cornerElevation);
        if (sample.triangleIndex != firstSample.triangleIndex || sample.column != firstSample.column) {
            return std::nullopt;
        }
        minimumElevation = std::min(minimumElevation, cornerElevation);
        maximumElevation = std::max(maximumElevation, cornerElevation);
    }
    // Convex spherical Delaunay triangle under gnomonic projection guarantees interior elevations stay bounded.
    const double bandCenter = surfaceVoxelColumnElevationMeters(firstSample.column);
    const double safeHalfBand = 0.45 * surfaceVoxelHeightMeters;
    return (minimumElevation >= bandCenter - safeHalfBand && maximumElevation <= bandCenter + safeHalfBand)
               ? std::optional<SurfaceVoxelColumn>{firstSample.column}
               : std::nullopt;
}

[[nodiscard]] std::optional<SurfaceVoxelColumn> readTileColumns(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    detail::SurfaceCollisionTileColumns& columns,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) noexcept {
    if (!relief) {
        return SurfaceVoxelColumn{};
    }
    const double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    const glm::dvec2 tileMinimumMeters = glm::dvec2(minimumCell - glm::ivec2{1, 1}) * inverseCellsPerMeter;
    const glm::dvec2 tileMaximumMeters =
        glm::dvec2(minimumCell + glm::ivec2{width + 1, width + 1}) * inverseCellsPerMeter;
    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters);
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        if (!overlap.touchesLiveBolideCraters && !overlap.touchesLiveSeismicEdits) {
            return relief->reference;
        }
        bool uniform = true;
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
            for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
                const auto center =
                    readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{eastOffset - 1, southOffset - 1}) /
                    radiusMeters;
                const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
                auto& column = columns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)];
                column = sampleSurfaceReliefWithHint(*relief, direction, triangleHint).column;
                uniform = uniform && column == columns.front().front();
            }
        }
        return uniform ? std::optional<SurfaceVoxelColumn>{columns.front().front()} : std::nullopt;
    }
    const auto& planetary = *relief->planetaryCells;
    // Keep Jolt collision 1:1 with rendered basalt magma-ocean crust relief even outside the 256 m local flow patch.
    const bool tileTouchesDynamicOverlay = overlap.touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                           overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits;
    if (!tileTouchesDynamicOverlay) {
        if (const auto uniform = findUniformPlanetaryColumn(explorer, planetary, radiusMeters, minimumCell)) {
            return uniform;
        }
    }
    bool uniform = true;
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
    for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
        for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
            const auto center =
                readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{eastOffset - 1, southOffset - 1}) /
                radiusMeters;
            const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
            auto& column = columns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)];
            column = tileTouchesDynamicOverlay
                         ? sampleSurfaceReliefWithHint(*relief, direction, triangleHint, nullptr, nullptr,
                                                       activeRegionalCraters, true, activeSingleTriangle)
                               .column
                         : samplePlanetarySurfaceWithHint(planetary, direction, triangleHint, nullptr, nullptr,
                                                          activeRegionalCraters, true, activeSingleTriangle)
                               .column;
            uniform = uniform && column == columns.front().front();
        }
    }
    return uniform ? std::optional<SurfaceVoxelColumn>{columns.front().front()} : std::nullopt;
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

} // namespace detail

SurfaceCollisionTile readSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    detail::SurfaceCollisionTileColumns columns{};
    if (const auto uniform = readTileColumns(explorer, relief, radiusMeters, minimumCell, columns,
                                             sharedRegionalCraters, sharedSingleTriangle)) {
        return *uniform;
    }
    return detail::buildMixedSurfaceCollisionTileShape(columns);
}

} // namespace derivean::engine::surfaceExplorer
