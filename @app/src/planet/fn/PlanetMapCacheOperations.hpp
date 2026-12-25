#pragma once

#include "planet-run/service/PlanetRun.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/PlanetMapCacheState.hpp"

#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::application {

inline void resetPlanetMapCache(PlanetMapCacheState& mapCache) noexcept {
    mapCache.surfaceMap.reset();
    mapCache.selectionRelief.reset();
    mapCache.pointOfInterestCatalog.reset();
    mapCache.mapRunIdentity = 0U;
    mapCache.mapRevision = 0U;
    mapCache.mapPublicationSerial = 0U;
    mapCache.selectionReliefRunIdentity = 0U;
    mapCache.selectionReliefRevision = 0U;
    mapCache.pointOfInterestRunIdentity = 0U;
    mapCache.pointOfInterestRevision = 0U;
}

inline void ensureActiveSelectionRelief(PlanetMapCacheState& mapCache, const engine::planetRun::Snapshot& snapshot) {
    const std::uint64_t revision = snapshot.revision();
    if (mapCache.surfaceMap && mapCache.surfaceMap->authoritativeRelief &&
        mapCache.mapRunIdentity == snapshot.runIdentity && mapCache.mapRevision == revision) {
        // The live surfaceMap already pins the exact relief with spatial index; drop any redundant fallback reference.
        mapCache.selectionRelief.reset();
        mapCache.selectionReliefRunIdentity = 0U;
        mapCache.selectionReliefRevision = 0U;
        return;
    }
    if (mapCache.selectionRelief && mapCache.selectionReliefRunIdentity == snapshot.runIdentity &&
        mapCache.selectionReliefRevision == revision) {
        return;
    }
    mapCache.selectionRelief = engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot);
    mapCache.selectionReliefRunIdentity = snapshot.runIdentity;
    mapCache.selectionReliefRevision = revision;
}

inline void synchronizePlanetMapCache(PlanetMapCacheState& mapCache, const engine::planetRun::Status& status,
                                      const engine::planetView::View& view, bool allowAsynchronousPreparation) {
    const std::uint64_t revision = status.snapshot->revision();
    if ((mapCache.mapRunIdentity != 0U && mapCache.mapRunIdentity != status.runIdentity) ||
        (mapCache.selectionReliefRunIdentity != 0U && mapCache.selectionReliefRunIdentity != status.runIdentity) ||
        (mapCache.pointOfInterestRunIdentity != 0U && mapCache.pointOfInterestRunIdentity != status.runIdentity)) {
        resetPlanetMapCache(mapCache);
    }
    if (mapCache.mapPreparationWorker) {
        std::uint64_t completedRevision = 0U;
        std::uint64_t completedPublicationSerial = 0U;
        std::shared_ptr<const render::world::PlanetSurfaceMap> completedSurfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> completedCatalog;
        if (mapCache.mapPreparationWorker->pollCompleted(status.runIdentity, completedRevision,
                                                         completedPublicationSerial, completedSurfaceMap,
                                                         completedCatalog) &&
            (!mapCache.surfaceMap || completedRevision > mapCache.mapRevision ||
             (completedRevision == mapCache.mapRevision &&
              completedPublicationSerial > mapCache.mapPublicationSerial))) {
            mapCache.surfaceMap = std::move(completedSurfaceMap);
            mapCache.mapRunIdentity = status.runIdentity;
            mapCache.mapRevision = completedRevision;
            mapCache.mapPublicationSerial = completedPublicationSerial;
            if (mapCache.selectionReliefRunIdentity == status.runIdentity &&
                mapCache.selectionReliefRevision <= completedRevision) {
                mapCache.selectionRelief.reset();
                mapCache.selectionReliefRunIdentity = 0U;
                mapCache.selectionReliefRevision = 0U;
            }
            if (completedCatalog && completedCatalog != mapCache.pointOfInterestCatalog) {
                mapCache.pointOfInterestCatalog = std::move(completedCatalog);
                mapCache.pointOfInterestRunIdentity = status.runIdentity;
                mapCache.pointOfInterestRevision = completedRevision;
            }
        }
    }
    const auto activeOverlayMode = engine::planetView::toOverlayMode(view.layer);
    const bool activeMapViewReady =
        mapCache.surfaceMap &&
        render::world::isPlanetSurfaceMapViewReady(*mapCache.surfaceMap, activeOverlayMode, view.vectorOverlay);
    const bool isLiveStepping = status.phase == engine::planetRun::Phase::running;
    const bool needsPointsOfInterestNow =
        !isLiveStepping && (mapCache.pointOfInterestRunIdentity != status.runIdentity ||
                            mapCache.pointOfInterestRevision != revision || !mapCache.pointOfInterestCatalog);
    const bool needsPreparation = mapCache.mapRunIdentity != status.runIdentity || mapCache.mapRevision != revision ||
                                  !mapCache.surfaceMap || !activeMapViewReady || needsPointsOfInterestNow;
    if (!needsPreparation) {
        return;
    }
    if (!mapCache.mapPreparationWorker) {
        mapCache.mapPreparationWorker = std::make_unique<PlanetMapPreparationWorker>();
    }
    if (allowAsynchronousPreparation || isLiveStepping) {
        // During live Deep-Time stepping, build ONLY the active diagnostic layer + vector overlay so map updates stay
        // fluid on every Deep-Time step. Once paused, build all layers and POIs immediately on the background worker
        // without waiting for an idle refinement delay.
        const render::world::PlanetSurfaceMapBuildOptions asynchronousBuildOptions{
            .buildAllDiagnosticLayers = !isLiveStepping,
            .activeOverlayMode = activeOverlayMode,
            .activeVectorOverlayMode = view.vectorOverlay,
        };
        mapCache.mapPreparationWorker->requestLatest(status.runIdentity, revision, status.configuration.seed,
                                                     status.snapshot, asynchronousBuildOptions);
    } else {
        const render::world::PlanetSurfaceMapBuildOptions exactBuildOptions{
            .buildAllDiagnosticLayers = true,
            .activeOverlayMode = activeOverlayMode,
            .activeVectorOverlayMode = view.vectorOverlay,
        };
        std::uint64_t exactPublicationSerial = 0U;
        mapCache.mapPreparationWorker->waitForExact(
            status.runIdentity, revision, status.configuration.seed, status.snapshot, mapCache.surfaceMap,
            mapCache.pointOfInterestCatalog, &exactPublicationSerial, exactBuildOptions);
        mapCache.mapRunIdentity = status.runIdentity;
        mapCache.mapRevision = revision;
        mapCache.mapPublicationSerial = exactPublicationSerial;
        if (mapCache.selectionReliefRunIdentity == status.runIdentity && mapCache.selectionReliefRevision <= revision) {
            mapCache.selectionRelief.reset();
            mapCache.selectionReliefRunIdentity = 0U;
            mapCache.selectionReliefRevision = 0U;
        }
        mapCache.pointOfInterestRunIdentity = status.runIdentity;
        mapCache.pointOfInterestRevision = revision;
    }
}

} // namespace derivean::application
