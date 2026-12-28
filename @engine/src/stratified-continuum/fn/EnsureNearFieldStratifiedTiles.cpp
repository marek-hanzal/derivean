#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"

#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::stratifiedContinuum {

bool ensureNearFieldStratifiedMatterVolumeTiles(const surfaceExplorer::SurfaceRelief* relief,
                                                const glm::dvec3& observerDirectionUnit, double planetRadiusMeters,
                                                core::WorkQueue* workQueue) {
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

    StratifiedTileCompilationParameters parameters{};
    parameters.requireActiveOutcropFeature = true;
    parameters.workQueue = workQueue;
    const double tileEdgeMeters =
        static_cast<double>(std::max(parameters.columnCountEast, parameters.columnCountNorth)) *
        std::clamp(parameters.columnSpacingMeters, 0.25, 2.0);
    const StratifiedMatterVolumeTileKey tileKey =
        locateStratifiedContinuumTileKey(unitDirection, planetRadiusMeters, tileEdgeMeters);

    auto& tileCache = *relief->stratifiedContinuumCache;
    if (tileCache.containsTileKey(tileKey) || tileCache.findResidentTileCoveringDirection(unitDirection) != nullptr) {
        return false;
    }

    const std::uint64_t revisionBefore = tileCache.mutationRevision();
    static_cast<void>(tileCache.acquireOrCompileTile(planetary, unitDirection, planetRadiusMeters, parameters));
    return tileCache.mutationRevision() != revisionBefore;
}

} // namespace derivean::engine::stratifiedContinuum
