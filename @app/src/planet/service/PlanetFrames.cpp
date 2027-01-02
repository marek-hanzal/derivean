// Cohesive PlanetControl frame-assembly unit (305 lines): synchronizes viewport, map-cache, sky, surface, and
// selection state into one immutable PlanetFrame snapshot.
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet/fn/PlanetMapCacheOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/fn/ExtractPlanetEarthshineState.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "world/fn/ExtractPlanetAtmosphericRenderingState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::application {
namespace {

[[nodiscard]] double sampleSnapshotMeanSurfaceTemperatureKelvin(const engine::planetRun::Snapshot* snapshot) noexcept {
    if (snapshot == nullptr || snapshot->surfaceGrid() == nullptr) {
        return 288.0;
    }
    const std::uint32_t cellCount = snapshot->surfaceGrid()->totalCellCount;
    const std::uint32_t sampleStride = std::max<std::uint32_t>(1U, cellCount / 256U);
    double temperatureSum = 0.0;
    std::size_t sampleCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; columnIndex += sampleStride) {
        temperatureSum += snapshot->surfaceSkinTemperatureKelvin(columnIndex);
        ++sampleCount;
    }
    return sampleCount > 0U ? (temperatureSum / static_cast<double>(sampleCount)) : 288.0;
}

} // namespace

void PlanetControl::resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity,
                                   bool guideVisible) {
    const float safeDensity = pixelDensity > 0.0f ? pixelDensity : 1.0f;
    if (viewport_.widthPixels != widthPixels || viewport_.heightPixels != heightPixels ||
        viewport_.pixelDensity != safeDensity || viewport_.guideVisible != guideVisible) {
        viewport_.widthPixels = std::max(widthPixels, 1U);
        viewport_.heightPixels = std::max(heightPixels, 1U);
        viewport_.pixelDensity = safeDensity;
        viewport_.guideVisible = guideVisible;
        viewport_.view = engine::planetView::clampFlatMapView(viewport_.view, currentViewportAspectRatio());
        invalidatePreparedFrame();
    }
}

bool PlanetControl::hasCompletedMapPreparation() const noexcept {
    if (!mapCache_.mapPreparationWorker) {
        return false;
    }
    const auto status = read();
    if (status.runIdentity == 0U) {
        return false;
    }
    const bool hasCachedForRun = mapCache_.surfaceMap != nullptr && mapCache_.mapRunIdentity == status.runIdentity;
    return mapCache_.mapPreparationWorker->hasCompletedNewerThan(
        status.runIdentity, hasCachedForRun ? mapCache_.mapRevision : 0U,
        hasCachedForRun ? mapCache_.mapPublicationSerial : 0U, hasCachedForRun);
}

bool PlanetControl::hasMapPreparationInFlight() const noexcept {
    return mapCache_.mapPreparationWorker && mapCache_.mapPreparationWorker->isWorkInFlight();
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare(bool allowAsynchronousPreparation) {
    static_cast<void>(pollBackgroundState());
    const auto status = read();
    const SDL_Rect viewport = currentPlanetViewport();
    const double aspect = viewport.h > 0 ? static_cast<double>(viewport.w) / static_cast<double>(viewport.h) : 1.6;
    if (isFlatMapActive()) {
        viewport_.view = engine::planetView::clampFlatMapView(viewport_.view, aspect);
    }

    const bool hasCommittedSnapshot = status.snapshot && status.snapshot->columns() != nullptr;
    const auto surfaceLanding = engine::planetRun::evaluateSurfaceLandingAvailability(status);
    if (hasCommittedSnapshot) {
        synchronizePlanetMapCache(mapCache_, status, viewport_.view, allowAsynchronousPreparation,
                                  viewport_.fastGenerationMode);
        // Skip 30-day local bolide bucket scans while Deep-Time is actively stepping (1 Myr/step) so rare post-Hadean
        // impact searches never stall the main UI render thread; forecast refreshes immediately upon pause.
        if (engine::planetRun::isActivePlanetRunPhase(status.phase)) {
            liveHazards_.cachedUpcomingBolide.reset();
        } else {
            refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
        }
    } else {
        liveHazards_.cachedUpcomingBolide.reset();
    }

    const auto samePrepared = [&] {
        if (!presentation_.prepared) {
            return false;
        }
        const bool sameBolideForecast =
            (!presentation_.prepared->upcomingBolide && !liveHazards_.cachedUpcomingBolide) ||
            (presentation_.prepared->upcomingBolide && liveHazards_.cachedUpcomingBolide &&
             presentation_.prepared->upcomingBolide->eventIdentifier ==
                 liveHazards_.cachedUpcomingBolide->eventIdentifier);
        return presentation_.prepared->status.runIdentity == status.runIdentity &&
               presentation_.prepared->status.phase == status.phase &&
               presentation_.prepared->status.targetStep == status.targetStep &&
               presentation_.prepared->status.error == status.error &&
               presentation_.prepared->status.snapshot == status.snapshot &&
               presentation_.prepared->view == viewport_.view &&
               presentation_.prepared->surfaceMap == mapCache_.surfaceMap &&
               presentation_.prepared->pointOfInterestCatalog == mapCache_.pointOfInterestCatalog &&
               presentation_.prepared->archetypeCatalog == mapCache_.archetypeCatalog && sameBolideForecast &&
               presentation_.prepared->surface.active == surfaceSession_.surface.active &&
               presentation_.prepared->surface.surfaceRevision == surfaceSession_.surfaceRevision &&
               presentation_.prepared->surface.surfaceLandingGeneration == surfaceSession_.surfaceLandingGeneration &&
               presentation_.prepared->viewport.x == viewport.x && presentation_.prepared->viewport.y == viewport.y &&
               presentation_.prepared->viewport.w == viewport.w && presentation_.prepared->viewport.h == viewport.h &&
               presentation_.prepared->pixelDensity == viewport_.pixelDensity &&
               presentation_.prepared->inspectorVisible == viewport_.inspectorVisible &&
               presentation_.prepared->performanceOverlayVisible == viewport_.performanceOverlayVisible &&
               presentation_.prepared->clayGeometryMode == viewport_.clayGeometryMode &&
               presentation_.prepared->fastGenerationMode == viewport_.fastGenerationMode &&
               presentation_.prepared->temporalResolutionMode == viewport_.temporalResolutionMode &&
               presentation_.prepared->temporalFixedRenderScale == viewport_.temporalFixedRenderScale &&
               presentation_.prepared->framePacingPolicy == viewport_.framePacingPolicy &&
               presentation_.prepared->quietLaptopModeSetting == viewport_.quietLaptopModeSetting &&
               presentation_.prepared->highDynamicRangePreference == viewport_.highDynamicRangePreference &&
               presentation_.prepared->surfaceLanding == surfaceLanding;
    };
    if (samePrepared()) {
        return presentation_.prepared;
    }

    auto frame = std::make_shared<PlanetFrame>();
    frame->status = status;
    frame->view = viewport_.view;
    frame->viewport = viewport;
    frame->pixelDensity = viewport_.pixelDensity;
    frame->aspectRatio = aspect;
    frame->inspectorVisible = viewport_.inspectorVisible;
    frame->performanceOverlayVisible = viewport_.performanceOverlayVisible;
    frame->clayGeometryMode = viewport_.clayGeometryMode;
    frame->fastGenerationMode = viewport_.fastGenerationMode;
    frame->temporalResolutionMode = viewport_.temporalResolutionMode;
    frame->temporalFixedRenderScale = viewport_.temporalFixedRenderScale;
    frame->framePacingPolicy = viewport_.framePacingPolicy;
    frame->quietLaptopModeSetting = viewport_.quietLaptopModeSetting;
    frame->highDynamicRangePreference = viewport_.highDynamicRangePreference;
    frame->surfaceLanding = surfaceLanding;

    if (hasCommittedSnapshot) {
        const std::uint64_t snapshotRevision = status.snapshot->revision();
        if (surfaceSession_.surface.active && !isSurfaceSynchronizedWithSnapshot(*status.snapshot)) {
            synchronizeSurfaceWithSnapshot(*status.snapshot);
        }
        frame->surfaceMap = mapCache_.surfaceMap;
        frame->pointOfInterestCatalog = mapCache_.pointOfInterestCatalog;
        frame->archetypeCatalog = mapCache_.archetypeCatalog;
        frame->effectivePhysicalTimestamp = computeEffectiveBolideTimestamp(*status.snapshot);
        frame->upcomingBolide = liveHazards_.cachedUpcomingBolide;
        frame->surface = surfaceSession_.surface;
        frame->surface.surfaceRevision = surfaceSession_.surfaceRevision;
        frame->surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
        frame->surface.activeTerrainTileCount = surfaceSession_.renderStatistics.visibleChunkCount;
        double meanSurfaceTemperatureKelvin = 288.0;
        if (presentation_.hasCachedMeanSurfaceTemperature &&
            presentation_.cachedMeanSurfaceTemperatureRunIdentity == status.runIdentity &&
            presentation_.cachedMeanSurfaceTemperatureSnapshotRevision == snapshotRevision) {
            meanSurfaceTemperatureKelvin = presentation_.cachedMeanSurfaceTemperatureKelvin;
        } else {
            const double balanceMeanSurfaceTemperatureKelvin = status.snapshot->balance.meanSurfaceTemperatureKelvin;
            meanSurfaceTemperatureKelvin =
                (std::isfinite(balanceMeanSurfaceTemperatureKelvin) && balanceMeanSurfaceTemperatureKelvin > 0.0)
                    ? balanceMeanSurfaceTemperatureKelvin
                    : sampleSnapshotMeanSurfaceTemperatureKelvin(status.snapshot.get());
            presentation_.cachedMeanSurfaceTemperatureRunIdentity = status.runIdentity;
            presentation_.cachedMeanSurfaceTemperatureSnapshotRevision = snapshotRevision;
            presentation_.cachedMeanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;
            presentation_.hasCachedMeanSurfaceTemperature = true;
        }
        if (!presentation_.hasCachedAtmosphereState ||
            presentation_.cachedAtmosphereRunIdentity != status.runIdentity ||
            presentation_.cachedAtmosphereSnapshotRevision != snapshotRevision) {
            presentation_.cachedAtmosphereState = render::world::extractPlanetAtmosphericRenderingState(
                *status.snapshot->columns(), meanSurfaceTemperatureKelvin);
            presentation_.cachedAtmosphereRunIdentity = status.runIdentity;
            presentation_.cachedAtmosphereSnapshotRevision = snapshotRevision;
            presentation_.hasCachedAtmosphereState = true;
        }
        const auto& planetAtmosphericRendering = presentation_.cachedAtmosphereState;
        if (surfaceSession_.surface.active) {
            frame->surfaceAtmosphericRendering = planetAtmosphericRendering;
        }
        const std::uint64_t astronomySeed =
            status.snapshot->planetSeed != 0U ? status.snapshot->planetSeed : status.configuration.seed;
        const bool hasSurfaceMap = mapCache_.surfaceMap != nullptr;
        if (!presentation_.hasCachedEarthshineState ||
            presentation_.cachedEarthshineRunIdentity != status.runIdentity ||
            presentation_.cachedEarthshineSnapshotRevision != snapshotRevision ||
            presentation_.cachedEarthshineHasSurfaceMap != hasSurfaceMap ||
            (hasSurfaceMap && (presentation_.cachedEarthshineMapRevision != mapCache_.mapRevision ||
                               presentation_.cachedEarthshineMapPublicationSerial != mapCache_.mapPublicationSerial))) {
            presentation_.cachedEarthshineState =
                render::world::extractPlanetEarthshineState(mapCache_.surfaceMap.get(), meanSurfaceTemperatureKelvin);
            presentation_.cachedEarthshineRunIdentity = status.runIdentity;
            presentation_.cachedEarthshineSnapshotRevision = snapshotRevision;
            presentation_.cachedEarthshineHasSurfaceMap = hasSurfaceMap;
            presentation_.cachedEarthshineMapRevision = hasSurfaceMap ? mapCache_.mapRevision : 0U;
            presentation_.cachedEarthshineMapPublicationSerial = hasSurfaceMap ? mapCache_.mapPublicationSerial : 0U;
            presentation_.hasCachedEarthshineState = true;
        }
        const auto& earthshineState = presentation_.cachedEarthshineState;
        const auto skyObservation = engine::surfaceSession::evaluatePlanetSkyObservation(
            status.snapshot->sample->time, viewport_.view, surfaceSession_.surface.active,
            surfaceSession_.surface.mapOverlayOpen, surfaceSession_.surface.localElapsedSeconds,
            surfaceSession_.surface.explorer, surfaceSession_.surface.relief.get(),
            status.snapshot->reference.meanSurfaceRadiusMeters, astronomySeed);
        frame->spaceSky = render::world::buildPlanetSpaceSkyLayout(
            skyObservation.sky, skyObservation.moonObservation, skyObservation.solarEclipse,
            skyObservation.lunarEclipse, status.snapshot->reference.meanSurfaceRadiusMeters, earthshineState,
            planetAtmosphericRendering);
        const bool inThreeDimensionalSurface =
            surfaceSession_.surface.active && !surfaceSession_.surface.mapOverlayOpen;
        if (viewport_.view.selection && !inThreeDimensionalSurface) {
            // Never run a synchronous full-process-relief build on the main UI thread while Deep-Time is stepping
            // or while an asynchronous full-relief upgrade is already in flight on the background map worker.
            const bool surfaceMapPinsExactFullRelief =
                mapCache_.surfaceMap && mapCache_.surfaceMap->hasFullProcessRelief &&
                mapCache_.mapRunIdentity == status.runIdentity && mapCache_.mapRevision == status.snapshot->revision();
            const bool includeFullSelectionRelief =
                surfaceMapPinsExactFullRelief || (!engine::planetRun::isActivePlanetRunPhase(status.phase) &&
                                                  !(allowAsynchronousPreparation && mapCache_.mapPreparationWorker &&
                                                    mapCache_.mapPreparationWorker->isWorkInFlight()));
            core::WorkQueue* const selectionWorkQueue =
                includeFullSelectionRelief ? ensureInteractiveWorkQueue() : nullptr;
            if (includeFullSelectionRelief) {
                ensureActiveSelectionRelief(mapCache_, *status.snapshot, selectionWorkQueue);
            }
            const engine::surfaceExplorer::SurfaceRelief* const activeLiveRelief =
                surfaceSession_.surface.active ? surfaceSession_.surface.relief.get() : nullptr;
            const bool activeLiveReliefHasFlow =
                activeLiveRelief != nullptr && activeLiveRelief->localFlow &&
                engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*activeLiveRelief->localFlow);
            const std::uint64_t activeLiveReliefRevision = activeLiveReliefHasFlow ? activeLiveRelief->revision : 0U;
            const bool canReuseCachedSelection =
                presentation_.cachedSelectionReading.has_value() &&
                presentation_.cachedSelectionSnapshot == status.snapshot &&
                presentation_.cachedSelection == viewport_.view.selection &&
                presentation_.cachedSelectionUsedFullRelief == includeFullSelectionRelief &&
                presentation_.cachedSelectionHadLiveFlow == activeLiveReliefHasFlow &&
                presentation_.cachedSelectionLiveReliefRevision == activeLiveReliefRevision;
            if (canReuseCachedSelection) {
                frame->selection = presentation_.cachedSelectionReading;
            } else {
                if (viewport_.view.selection->followsSurfaceDepth) {
                    // Re-project surface/depth-anchored selections against the latest committed surface radius so
                    // evolving topography never leaves the inspector floating above ground or shifted in depth, while
                    // preserving explicit fixed 3D position probes (including exterior vacuum coordinates).
                    const auto reprojectedSelection = engine::planetView::selectAtDepth(
                        *status.snapshot, *viewport_.view.selection, viewport_.view.selection->depthMeters,
                        includeFullSelectionRelief, activeLiveRelief);
                    if (reprojectedSelection) {
                        viewport_.view.selection = *reprojectedSelection;
                        frame->view.selection = *reprojectedSelection;
                    }
                }
                frame->selection = engine::planetView::inspectPosition(
                    *status.snapshot, viewport_.view.selection->positionMeters, includeFullSelectionRelief,
                    selectionWorkQueue, activeLiveRelief);
                retireOffMainThread(std::move(presentation_.cachedSelectionSnapshot));
                presentation_.cachedSelectionSnapshot = status.snapshot;
                presentation_.cachedSelection = viewport_.view.selection;
                presentation_.cachedSelectionReading = frame->selection;
                presentation_.cachedSelectionUsedFullRelief = includeFullSelectionRelief;
                presentation_.cachedSelectionHadLiveFlow = activeLiveReliefHasFlow;
                presentation_.cachedSelectionLiveReliefRevision = activeLiveReliefRevision;
            }
        } else if (!viewport_.view.selection &&
                   (presentation_.cachedSelectionSnapshot || presentation_.cachedSelection ||
                    presentation_.cachedSelectionReading)) {
            retireOffMainThread(std::move(presentation_.cachedSelectionSnapshot));
            presentation_.cachedSelection.reset();
            presentation_.cachedSelectionReading.reset();
            presentation_.cachedSelectionUsedFullRelief = false;
            presentation_.cachedSelectionHadLiveFlow = false;
            presentation_.cachedSelectionLiveReliefRevision = 0U;
        }
    } else {
        frame->surface = surfaceSession_.surface;
        frame->surface.surfaceRevision = surfaceSession_.surfaceRevision;
        frame->surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
        frame->surface.activeTerrainTileCount = surfaceSession_.renderStatistics.visibleChunkCount;
        const auto fallbackObservation = engine::surfaceSession::evaluatePlanetSkyObservation(
            {}, viewport_.view, surfaceSession_.surface.active, surfaceSession_.surface.mapOverlayOpen,
            surfaceSession_.surface.localElapsedSeconds, surfaceSession_.surface.explorer,
            surfaceSession_.surface.relief.get(), 6.371e6, 0U);
        frame->spaceSky = render::world::buildPlanetSpaceSkyLayout(
            fallbackObservation.sky, fallbackObservation.moonObservation, fallbackObservation.solarEclipse,
            fallbackObservation.lunarEclipse, 6.371e6, {});
    }

    retireOffMainThread(std::move(presentation_.prepared));
    presentation_.prepared = frame;
    return frame;
}

} // namespace derivean::application
