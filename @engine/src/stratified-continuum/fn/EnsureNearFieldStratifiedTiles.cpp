#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"

#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::stratifiedContinuum {

bool ensureNearFieldStratifiedMatterVolumeTiles(const surfaceExplorer::SurfaceRelief* relief,
                                                const glm::dvec3& observerDirectionUnit, double planetRadiusMeters,
                                                core::WorkQueue* workQueue, std::size_t maximumNewTilesToCompile,
                                                bool* hasRemainingUncompiledTilesOut) {
    if (hasRemainingUncompiledTilesOut != nullptr) {
        *hasRemainingUncompiledTilesOut = false;
    }
    if (relief == nullptr || !relief->stratifiedContinuumCache || !relief->planetaryCells ||
        !std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0)) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    if (!planetary.processFields.valid || !planetary.processFields.regionalLandscapeCache ||
        !planetary.processFields.regionalLandscapeCache->isValid()) {
        return false;
    }
    const double directionLength = glm::length(observerDirectionUnit);
    if (!std::isfinite(directionLength) || directionLength <= 1.0e-12) {
        return false;
    }
    const glm::dvec3 unitDirection = observerDirectionUnit / directionLength;

    auto& tileCache = *relief->stratifiedContinuumCache;
    // Only short-circuit for explicitly registered synthetic/live-injected tiles, never for adjacent regional tiles
    // whose decaying outer aprons still cover observerDirectionUnit.
    if (tileCache.hasExplicitResidentTileCoveringDirection(unitDirection)) {
        return false;
    }

    StratifiedTileCompilationParameters parameters{};
    parameters.requireActiveOutcropFeature = true;
    parameters.workQueue = workQueue;
    const double tileEdgeMeters =
        static_cast<double>(std::max(parameters.columnCountEast, parameters.columnCountNorth)) *
        std::clamp(parameters.columnSpacingMeters, 0.25, 2.0);
    const double tilePitchMeters =
        computeStratifiedTileNominalPitchMeters(tileEdgeMeters, parameters.edgeBlendMarginMeters);

    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, sphereEast, sphereNorth);
    constexpr double nearFieldPrefetchRadiusMeters = 36.0;
    const std::array<glm::dvec2, 5U> probeOffsetsMeters{{
        {0.0, 0.0},
        {nearFieldPrefetchRadiusMeters, nearFieldPrefetchRadiusMeters},
        {-nearFieldPrefetchRadiusMeters, nearFieldPrefetchRadiusMeters},
        {nearFieldPrefetchRadiusMeters, -nearFieldPrefetchRadiusMeters},
        {-nearFieldPrefetchRadiusMeters, -nearFieldPrefetchRadiusMeters},
    }};

    std::array<StratifiedMatterVolumeTileKey, 5U> seenKeys{};
    std::size_t seenKeyCount = 0U;
    const std::size_t maximumPrefetchTiles =
        std::min<std::size_t>(probeOffsetsMeters.size(), tileCache.maximumResidentTiles());
    const std::uint64_t revisionBefore = tileCache.mutationRevision();
    std::size_t compiledTileCount = 0U;
    for (const glm::dvec2& offsetMeters : probeOffsetsMeters) {
        if (seenKeyCount >= maximumPrefetchTiles) {
            break;
        }
        const glm::dvec3 probeDirection =
            glm::normalize(unitDirection + (offsetMeters.x / planetRadiusMeters) * sphereEast +
                           (offsetMeters.y / planetRadiusMeters) * sphereNorth);
        const StratifiedMatterVolumeTileKey key =
            locateStratifiedContinuumTileKey(probeDirection, planetRadiusMeters, tilePitchMeters);
        bool alreadyVisited = false;
        for (std::size_t index = 0U; index < seenKeyCount; ++index) {
            if (seenKeys[index] == key) {
                alreadyVisited = true;
                break;
            }
        }
        if (alreadyVisited) {
            continue;
        }
        seenKeys[seenKeyCount++] = key;
        if (tileCache.containsTileKey(key)) {
            continue;
        }
        if (compiledTileCount >= maximumNewTilesToCompile) {
            if (hasRemainingUncompiledTilesOut != nullptr) {
                *hasRemainingUncompiledTilesOut = true;
            }
            break;
        }
        static_cast<void>(tileCache.acquireOrCompileTile(planetary, probeDirection, planetRadiusMeters, parameters));
        ++compiledTileCount;
    }
    return tileCache.mutationRevision() != revisionBefore;
}

} // namespace derivean::engine::stratifiedContinuum
