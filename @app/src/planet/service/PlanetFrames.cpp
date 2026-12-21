// Cohesive planet frame builder (~279 lines): synchronizes live PlanetState snapshots, astronomy illumination,
// active-layer-only background map preparation requests, and UI frame telemetry for PlanetControl.
#include "planet/service/PlanetControl.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/fn/ExtractPlanetEarthshineState.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/vec3.hpp>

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

render::world::SpaceSkyLayout evaluateSpaceSky(const simulation::time::SampleTime& sampleTime,
                                               const engine::planetView::View& view, const PlanetSurfaceFrame& surface,
                                               double planetRadiusMeters, std::uint64_t astronomySeed,
                                               const simulation::astronomy::PlanetEarthshineState& planetEarthshine) {
    auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
    orbitConfiguration.astronomySeed = astronomySeed;
    auto clock = sampleTime.elapsedSeconds.toSimulationClock();
    if (surface.active && surface.localElapsedSeconds > 0.0) {
        clock = simulation::time::advanceSimulationClock(clock, surface.localElapsedSeconds);
    }
    const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, clock);
    simulation::math::Vector3Double observerPositionMeters{};
    if (surface.active && !surface.mapOverlayOpen) {
        const auto surfaceView = engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, planetRadiusMeters,
                                                                                  surface.relief.get());
        const glm::dvec3 worldEye = engine::surfaceExplorer::surfaceDirectionToWorld(
            surface.explorer, surfaceView.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
        observerPositionMeters = {worldEye.x, worldEye.y, worldEye.z};
    } else {
        const auto cameraState = engine::planetView::toCameraState(view);
        const glm::dvec3 cameraRenderPosition = glm::dvec3(engine::camera::computeActiveCameraPosition(cameraState));
        const double metersPerRenderUnit =
            planetRadiusMeters / static_cast<double>(engine::camera::orbitalGlobeRenderRadius);
        observerPositionMeters = {
            cameraRenderPosition.x * metersPerRenderUnit,
            cameraRenderPosition.y * metersPerRenderUnit,
            cameraRenderPosition.z * metersPerRenderUnit,
        };
    }
    const auto moonObservation = simulation::astronomy::observeMoon(sky, observerPositionMeters);
    const auto solarEclipse =
        simulation::astronomy::observeSolarEclipse(sky, observerPositionMeters, planetRadiusMeters);
    const auto lunarEclipse = simulation::astronomy::evaluateLunarEclipse(sky, planetRadiusMeters);
    return render::world::buildPlanetSpaceSkyLayout(sky, moonObservation, solarEclipse, lunarEclipse,
                                                    planetRadiusMeters, planetEarthshine);
}

} // namespace

void PlanetControl::resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity,
                                   bool guideVisible) {
    const float safeDensity = pixelDensity > 0.0f ? pixelDensity : 1.0f;
    if (widthPixels_ != widthPixels || heightPixels_ != heightPixels || pixelDensity_ != safeDensity ||
        guideVisible_ != guideVisible) {
        widthPixels_ = std::max(widthPixels, 1U);
        heightPixels_ = std::max(heightPixels, 1U);
        pixelDensity_ = safeDensity;
        guideVisible_ = guideVisible;
        view_ = engine::planetView::clampFlatMapView(view_, currentViewportAspectRatio());
        prepared_.reset();
    }
}

bool PlanetControl::hasCompletedMapPreparation() const noexcept {
    if (!mapPreparationWorker_) {
        return false;
    }
    const auto status = read();
    if (status.runIdentity == 0U) {
        return false;
    }
    const bool hasCachedForRun = cachedSurfaceMap_ != nullptr && cachedMapRunIdentity_ == status.runIdentity;
    return mapPreparationWorker_->hasCompletedNewerThan(status.runIdentity, hasCachedForRun ? cachedMapRevision_ : 0U,
                                                        hasCachedForRun ? cachedMapPublicationSerial_ : 0U,
                                                        hasCachedForRun);
}

bool PlanetControl::hasMapPreparationInFlight() const noexcept {
    return mapPreparationWorker_ && mapPreparationWorker_->isWorkInFlight();
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare(bool allowAsynchronousPreparation) {
    static_cast<void>(pollBackgroundState());
    const auto status = read();
    const SDL_Rect viewport = currentPlanetViewport();
    const double aspect = viewport.h > 0 ? static_cast<double>(viewport.w) / static_cast<double>(viewport.h) : 1.6;
    if (isFlatMapActive()) {
        view_ = engine::planetView::clampFlatMapView(view_, aspect);
    }

    const bool hasCommittedSnapshot = status.snapshot && status.snapshot->columns() != nullptr;
    if (hasCommittedSnapshot) {
        const std::uint64_t revision = status.snapshot->revision();
        if (cachedMapRunIdentity_ != status.runIdentity) {
            cachedSurfaceMap_.reset();
            cachedPointOfInterestCatalog_.reset();
            cachedMapRunIdentity_ = 0U;
            cachedMapRevision_ = 0U;
            cachedMapPublicationSerial_ = 0U;
            cachedPointOfInterestRunIdentity_ = 0U;
            cachedPointOfInterestRevision_ = 0U;
        }
        if (mapPreparationWorker_) {
            std::uint64_t completedRevision = 0U;
            std::uint64_t completedPublicationSerial = 0U;
            std::shared_ptr<const render::world::PlanetSurfaceMap> completedSurfaceMap;
            std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> completedCatalog;
            if (mapPreparationWorker_->pollCompleted(status.runIdentity, completedRevision, completedPublicationSerial,
                                                     completedSurfaceMap, completedCatalog) &&
                (!cachedSurfaceMap_ || completedRevision > cachedMapRevision_ ||
                 (completedRevision == cachedMapRevision_ &&
                  completedPublicationSerial > cachedMapPublicationSerial_))) {
                cachedSurfaceMap_ = std::move(completedSurfaceMap);
                cachedMapRunIdentity_ = status.runIdentity;
                cachedMapRevision_ = completedRevision;
                cachedMapPublicationSerial_ = completedPublicationSerial;
                if (completedCatalog && completedCatalog != cachedPointOfInterestCatalog_) {
                    cachedPointOfInterestCatalog_ = std::move(completedCatalog);
                    cachedPointOfInterestRunIdentity_ = status.runIdentity;
                    cachedPointOfInterestRevision_ = completedRevision;
                }
            }
        }
        const auto activeOverlayMode = engine::planetView::toOverlayMode(view_.layer);
        const bool activeMapViewReady =
            cachedSurfaceMap_ &&
            render::world::isPlanetSurfaceMapViewReady(*cachedSurfaceMap_, activeOverlayMode, view_.vectorOverlay);
        const bool isLiveStepping = status.phase == engine::planetRun::Phase::running;
        const bool needsPointsOfInterestNow =
            !isLiveStepping && (cachedPointOfInterestRunIdentity_ != status.runIdentity ||
                                cachedPointOfInterestRevision_ != revision || !cachedPointOfInterestCatalog_);
        const bool needsPreparation = cachedMapRunIdentity_ != status.runIdentity || cachedMapRevision_ != revision ||
                                      !cachedSurfaceMap_ || !activeMapViewReady || needsPointsOfInterestNow;
        if (needsPreparation) {
            if (!mapPreparationWorker_) {
                mapPreparationWorker_ = std::make_unique<PlanetMapPreparationWorker>();
            }
            if (allowAsynchronousPreparation || isLiveStepping) {
                // During live Deep-Time stepping, build ONLY the active diagnostic layer + vector overlay so map
                // updates stay fluid on every Deep-Time step. Once paused, build all layers and POIs immediately on
                // the background worker without waiting for an idle refinement delay.
                const render::world::PlanetSurfaceMapBuildOptions asyncBuildOptions{
                    .buildAllDiagnosticLayers = !isLiveStepping,
                    .activeOverlayMode = activeOverlayMode,
                    .activeVectorOverlayMode = view_.vectorOverlay,
                };
                mapPreparationWorker_->requestLatest(status.runIdentity, revision, status.configuration.seed,
                                                     status.snapshot, asyncBuildOptions);
            } else {
                const render::world::PlanetSurfaceMapBuildOptions exactBuildOptions{
                    .buildAllDiagnosticLayers = true,
                    .activeOverlayMode = activeOverlayMode,
                    .activeVectorOverlayMode = view_.vectorOverlay,
                };
                std::uint64_t exactPublicationSerial = 0U;
                mapPreparationWorker_->waitForExact(status.runIdentity, revision, status.configuration.seed,
                                                    status.snapshot, cachedSurfaceMap_, cachedPointOfInterestCatalog_,
                                                    &exactPublicationSerial, exactBuildOptions);
                cachedMapRunIdentity_ = status.runIdentity;
                cachedMapRevision_ = revision;
                cachedMapPublicationSerial_ = exactPublicationSerial;
                cachedPointOfInterestRunIdentity_ = status.runIdentity;
                cachedPointOfInterestRevision_ = revision;
            }
        }
        // Skip 30-day local bolide bucket scans while Deep-Time is actively stepping (1 Myr/step) so rare post-Hadean
        // impact searches never stall the main UI render thread; forecast refreshes immediately upon pause.
        if (status.phase == engine::planetRun::Phase::running) {
            cachedUpcomingBolide_.reset();
        } else {
            refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
        }
    } else {
        cachedUpcomingBolide_.reset();
    }

    const auto samePrepared = [&] {
        if (!prepared_) {
            return false;
        }
        const bool sameBolideForecast =
            (!prepared_->upcomingBolide && !cachedUpcomingBolide_) ||
            (prepared_->upcomingBolide && cachedUpcomingBolide_ &&
             prepared_->upcomingBolide->eventIdentifier == cachedUpcomingBolide_->eventIdentifier);
        return prepared_->status.runIdentity == status.runIdentity && prepared_->status.phase == status.phase &&
               prepared_->status.targetStep == status.targetStep && prepared_->status.error == status.error &&
               prepared_->status.snapshot == status.snapshot && prepared_->view == view_ &&
               prepared_->surfaceMap == cachedSurfaceMap_ &&
               prepared_->pointOfInterestCatalog == cachedPointOfInterestCatalog_ && sameBolideForecast &&
               prepared_->surface.surfaceRevision == surfaceRevision_ && prepared_->viewport.x == viewport.x &&
               prepared_->viewport.y == viewport.y && prepared_->viewport.w == viewport.w &&
               prepared_->viewport.h == viewport.h && prepared_->pixelDensity == pixelDensity_ &&
               prepared_->inspectorVisible == inspectorVisible_;
    };
    if (samePrepared()) {
        return prepared_;
    }

    auto frame = std::make_shared<PlanetFrame>();
    frame->status = status;
    frame->view = view_;
    frame->viewport = viewport;
    frame->pixelDensity = pixelDensity_;
    frame->aspectRatio = aspect;
    frame->inspectorVisible = inspectorVisible_;

    if (hasCommittedSnapshot) {
        if (surface_.active) {
            synchronizeSurfaceWithSnapshot(*status.snapshot);
        }
        frame->surfaceMap = cachedSurfaceMap_;
        frame->pointOfInterestCatalog = cachedPointOfInterestCatalog_;
        frame->effectivePhysicalTimestamp = computeEffectiveBolideTimestamp(*status.snapshot);
        frame->upcomingBolide = cachedUpcomingBolide_;
        frame->surface = surface_;
        frame->surface.surfaceRevision = surfaceRevision_;
        const std::uint64_t astronomySeed =
            status.snapshot->planetSeed != 0U ? status.snapshot->planetSeed : status.configuration.seed;
        const auto earthshineState = render::world::extractPlanetEarthshineState(
            cachedSurfaceMap_.get(), sampleSnapshotMeanSurfaceTemperatureKelvin(status.snapshot.get()));
        frame->spaceSky =
            evaluateSpaceSky(status.snapshot->sample->time, view_, surface_,
                             status.snapshot->reference.meanSurfaceRadiusMeters, astronomySeed, earthshineState);
        if (view_.selection) {
            if (view_.selection->followsSurfaceDepth) {
                // Re-project surface/depth-anchored selections against the latest committed surface radius so evolving
                // topography never leaves the inspector floating above ground or shifted in depth, while preserving
                // explicit fixed 3D position probes (including exterior vacuum coordinates).
                const auto reprojectedSelection =
                    engine::planetView::selectAtDepth(*status.snapshot, *view_.selection, view_.selection->depthMeters);
                if (reprojectedSelection) {
                    view_.selection = *reprojectedSelection;
                    frame->view.selection = *reprojectedSelection;
                }
            }
            frame->selection = engine::planetView::inspectPosition(*status.snapshot, view_.selection->positionMeters);
        }
    } else {
        frame->surface = surface_;
        frame->surface.surfaceRevision = surfaceRevision_;
        frame->spaceSky = evaluateSpaceSky({}, view_, surface_, 6.371e6, 0U, {});
    }

    prepared_ = frame;
    return frame;
}

} // namespace derivean::application
