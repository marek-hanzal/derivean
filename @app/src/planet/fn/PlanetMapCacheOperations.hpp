#pragma once

#include "planet-run/service/PlanetRun.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/PlanetMapCacheState.hpp"

#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::application {

inline void retirePlanetMapCacheObject(PlanetMapCacheState& mapCache, std::shared_ptr<const void> object) noexcept {
    if (object && mapCache.mapPreparationWorker) {
        mapCache.mapPreparationWorker->retireObject(std::move(object));
    }
}

inline void resetPlanetMapCache(PlanetMapCacheState& mapCache) noexcept {
    retirePlanetMapCacheObject(mapCache, std::move(mapCache.surfaceMap));
    retirePlanetMapCacheObject(mapCache, std::move(mapCache.selectionRelief));
    retirePlanetMapCacheObject(mapCache, std::move(mapCache.pointOfInterestCatalog));
    retirePlanetMapCacheObject(mapCache, std::move(mapCache.archetypeCatalog));
    mapCache.mapRunIdentity = 0U;
    mapCache.mapRevision = 0U;
    mapCache.mapPublicationSerial = 0U;
    mapCache.selectionReliefRunIdentity = 0U;
    mapCache.selectionReliefRevision = 0U;
    mapCache.pointOfInterestRunIdentity = 0U;
    mapCache.pointOfInterestRevision = 0U;
    mapCache.archetypeCatalogRunIdentity = 0U;
    mapCache.archetypeCatalogRevision = 0U;
}

inline void ensureActiveSelectionRelief(PlanetMapCacheState& mapCache, const engine::planetRun::Snapshot& snapshot,
                                        core::WorkQueue* workQueue = nullptr) {
    const std::uint64_t revision = snapshot.revision();
    if (mapCache.surfaceMap && mapCache.surfaceMap->hasFullProcessRelief && mapCache.surfaceMap->authoritativeRelief &&
        mapCache.mapRunIdentity == snapshot.runIdentity && mapCache.mapRevision == revision) {
        // The live surfaceMap already pins the exact relief with spatial index; drop any redundant fallback reference.
        retirePlanetMapCacheObject(mapCache, std::move(mapCache.selectionRelief));
        mapCache.selectionReliefRunIdentity = 0U;
        mapCache.selectionReliefRevision = 0U;
        return;
    }
    if (mapCache.selectionRelief && mapCache.selectionReliefRunIdentity == snapshot.runIdentity &&
        mapCache.selectionReliefRevision == revision) {
        return;
    }
    retirePlanetMapCacheObject(mapCache, std::move(mapCache.selectionRelief));
    mapCache.selectionRelief = engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, workQueue);
    mapCache.selectionReliefRunIdentity = snapshot.runIdentity;
    mapCache.selectionReliefRevision = revision;
}

inline void synchronizePlanetMapCache(PlanetMapCacheState& mapCache, const engine::planetRun::Status& status,
                                      const engine::planetView::View& view, bool allowAsynchronousPreparation,
                                      bool fastGenerationMode = false) {
    const std::uint64_t revision = status.snapshot->revision();
    if ((mapCache.mapRunIdentity != 0U && mapCache.mapRunIdentity != status.runIdentity) ||
        (mapCache.selectionReliefRunIdentity != 0U && mapCache.selectionReliefRunIdentity != status.runIdentity) ||
        (mapCache.pointOfInterestRunIdentity != 0U && mapCache.pointOfInterestRunIdentity != status.runIdentity) ||
        (mapCache.archetypeCatalogRunIdentity != 0U && mapCache.archetypeCatalogRunIdentity != status.runIdentity)) {
        resetPlanetMapCache(mapCache);
    }
    if (mapCache.mapPreparationWorker) {
        std::uint64_t completedRevision = 0U;
        std::uint64_t completedPublicationSerial = 0U;
        std::uint64_t completedPointOfInterestRevision = 0U;
        std::uint64_t completedArchetypeCatalogRevision = 0U;
        std::shared_ptr<const render::world::PlanetSurfaceMap> completedSurfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> completedCatalog;
        std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> completedArchetypeCatalog;
        if (mapCache.mapPreparationWorker->pollCompleted(
                status.runIdentity, completedRevision, completedPublicationSerial, completedSurfaceMap,
                completedCatalog, completedPointOfInterestRevision, &completedArchetypeCatalog,
                &completedArchetypeCatalogRevision) &&
            (!mapCache.surfaceMap || completedRevision > mapCache.mapRevision ||
             (completedRevision == mapCache.mapRevision &&
              completedPublicationSerial > mapCache.mapPublicationSerial))) {
            retirePlanetMapCacheObject(mapCache, std::move(mapCache.surfaceMap));
            mapCache.surfaceMap = std::move(completedSurfaceMap);
            mapCache.mapRunIdentity = status.runIdentity;
            mapCache.mapRevision = completedRevision;
            mapCache.mapPublicationSerial = completedPublicationSerial;
            if (mapCache.surfaceMap && mapCache.surfaceMap->hasFullProcessRelief &&
                mapCache.selectionReliefRunIdentity == status.runIdentity &&
                mapCache.selectionReliefRevision <= completedRevision) {
                retirePlanetMapCacheObject(mapCache, std::move(mapCache.selectionRelief));
                mapCache.selectionReliefRunIdentity = 0U;
                mapCache.selectionReliefRevision = 0U;
            }
            if (completedCatalog && (completedCatalog != mapCache.pointOfInterestCatalog ||
                                     mapCache.pointOfInterestRunIdentity != status.runIdentity ||
                                     mapCache.pointOfInterestRevision != completedPointOfInterestRevision)) {
                retirePlanetMapCacheObject(mapCache, std::move(mapCache.pointOfInterestCatalog));
                mapCache.pointOfInterestCatalog = std::move(completedCatalog);
                mapCache.pointOfInterestRunIdentity = status.runIdentity;
                mapCache.pointOfInterestRevision = completedPointOfInterestRevision;
            }
            if (completedArchetypeCatalog && (completedArchetypeCatalog != mapCache.archetypeCatalog ||
                                              mapCache.archetypeCatalogRunIdentity != status.runIdentity ||
                                              mapCache.archetypeCatalogRevision != completedArchetypeCatalogRevision)) {
                retirePlanetMapCacheObject(mapCache, std::move(mapCache.archetypeCatalog));
                mapCache.archetypeCatalog = std::move(completedArchetypeCatalog);
                mapCache.archetypeCatalogRunIdentity = status.runIdentity;
                mapCache.archetypeCatalogRevision = completedArchetypeCatalogRevision;
            }
        }
    }
    const auto activeOverlayMode = engine::planetView::toOverlayMode(view.layer);
    const bool isLiveStepping = engine::planetRun::isActivePlanetRunPhase(status.phase);
    const bool requireFullProcessRelief =
        !isLiveStepping || render::world::overlayRequiresFullProcessRelief(activeOverlayMode, view.vectorOverlay);
    const bool hasCachedMapForRun = mapCache.surfaceMap != nullptr && mapCache.mapRunIdentity == status.runIdentity;
    const bool activeOverlayReadyOnCachedMap =
        hasCachedMapForRun && render::world::isPlanetSurfaceMapViewReady(*mapCache.surfaceMap, activeOverlayMode,
                                                                         view.vectorOverlay, requireFullProcessRelief);
    if (isLiveStepping && fastGenerationMode && allowAsynchronousPreparation && activeOverlayReadyOnCachedMap) {
        // Fast Generation mode holds the last committed orbital map static during active stepping so CPU and GPU
        // stay dedicated to generation and smooth camera interaction; pause or layer switches refresh immediately.
        if (mapCache.mapPreparationWorker) {
            mapCache.mapPreparationWorker->cancelPendingLiveRequest();
        }
        return;
    }
    const bool activeMapViewReady =
        activeOverlayReadyOnCachedMap && (isLiveStepping || mapCache.surfaceMap->allDiagnosticLayersBuilt);
    const bool needsPointsOfInterestNow =
        !isLiveStepping && (mapCache.pointOfInterestRunIdentity != status.runIdentity ||
                            mapCache.pointOfInterestRevision != revision || !mapCache.pointOfInterestCatalog);
    const bool needsArchetypeCatalogNow =
        !isLiveStepping && (mapCache.archetypeCatalogRunIdentity != status.runIdentity ||
                            mapCache.archetypeCatalogRevision != revision || !mapCache.archetypeCatalog);
    const bool needsPreparation = mapCache.mapRunIdentity != status.runIdentity || mapCache.mapRevision != revision ||
                                  !mapCache.surfaceMap || !activeMapViewReady || needsPointsOfInterestNow ||
                                  needsArchetypeCatalogNow;
    if (!needsPreparation) {
        return;
    }
    if (!mapCache.mapPreparationWorker) {
        mapCache.mapPreparationWorker = std::make_unique<PlanetMapPreparationWorker>();
    }
    if (allowAsynchronousPreparation || isLiveStepping) {
        // During live Deep-Time stepping, build ONLY the active overlay in fast orbital mode (skipping climate/wave/
        // drainage PDE solves and crater indexing unless Precipitation/Aridity is viewed). Once paused, immediately
        // upgrade to full process relief, all diagnostic layers, and POIs on the background worker.
        const render::world::PlanetSurfaceMapBuildOptions asynchronousBuildOptions{
            .buildAllDiagnosticLayers = !isLiveStepping,
            .fastOrbitalLivePlayback = !requireFullProcessRelief,
            .activeOverlayMode = activeOverlayMode,
            .activeVectorOverlayMode = view.vectorOverlay,
            .showEdgeOverlay = false,
        };
        mapCache.mapPreparationWorker->requestLatest(status.runIdentity, revision, status.configuration.seed,
                                                     status.snapshot, asynchronousBuildOptions);
    } else {
        const render::world::PlanetSurfaceMapBuildOptions exactBuildOptions{
            .buildAllDiagnosticLayers = true,
            .fastOrbitalLivePlayback = false,
            .activeOverlayMode = activeOverlayMode,
            .activeVectorOverlayMode = view.vectorOverlay,
            .showEdgeOverlay = false,
        };
        std::uint64_t exactPublicationSerial = 0U;
        std::shared_ptr<const render::world::PlanetSurfaceMap> nextSurfaceMap;
        std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> nextCatalog;
        std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> nextArchetypeCatalog;
        mapCache.mapPreparationWorker->waitForExact(status.runIdentity, revision, status.configuration.seed,
                                                    status.snapshot, nextSurfaceMap, nextCatalog,
                                                    &exactPublicationSerial, exactBuildOptions, &nextArchetypeCatalog);
        retirePlanetMapCacheObject(mapCache, std::move(mapCache.surfaceMap));
        retirePlanetMapCacheObject(mapCache, std::move(mapCache.pointOfInterestCatalog));
        retirePlanetMapCacheObject(mapCache, std::move(mapCache.archetypeCatalog));
        mapCache.surfaceMap = std::move(nextSurfaceMap);
        mapCache.pointOfInterestCatalog = std::move(nextCatalog);
        mapCache.archetypeCatalog = std::move(nextArchetypeCatalog);
        mapCache.mapRunIdentity = status.runIdentity;
        mapCache.mapRevision = revision;
        mapCache.mapPublicationSerial = exactPublicationSerial;
        if (mapCache.selectionReliefRunIdentity == status.runIdentity && mapCache.selectionReliefRevision <= revision) {
            retirePlanetMapCacheObject(mapCache, std::move(mapCache.selectionRelief));
            mapCache.selectionReliefRunIdentity = 0U;
            mapCache.selectionReliefRevision = 0U;
        }
        mapCache.pointOfInterestRunIdentity = status.runIdentity;
        mapCache.pointOfInterestRevision = revision;
        mapCache.archetypeCatalogRunIdentity = status.runIdentity;
        mapCache.archetypeCatalogRevision = revision;
    }
}

} // namespace derivean::application
