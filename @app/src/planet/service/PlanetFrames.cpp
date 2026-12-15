#include "planet/service/PlanetControl.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"

#include <algorithm>
#include <glm/vec3.hpp>

namespace derivean::application {
namespace {

render::world::SpaceSkyLayout evaluateSpaceSky(const simulation::time::SampleTime& sampleTime,
                                               const engine::planetView::View& view, const PlanetSurfaceFrame& surface,
                                               double planetRadiusMeters) {
    static const auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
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
                                                    planetRadiusMeters);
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

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare() {
    static_cast<void>(pumpStorage());
    const auto combined = readWithStorage();
    const auto& status = combined.run;
    const SDL_Rect viewport = currentPlanetViewport();
    const double aspect = viewport.h > 0 ? static_cast<double>(viewport.w) / static_cast<double>(viewport.h) : 1.6;
    if (isFlatMapActive()) {
        view_ = engine::planetView::clampFlatMapView(view_, aspect);
    }

    const auto samePrepared = [&] {
        if (!prepared_) {
            return false;
        }
        return prepared_->status.runIdentity == status.runIdentity && prepared_->status.phase == status.phase &&
               prepared_->status.targetStep == status.targetStep && prepared_->status.error == status.error &&
               prepared_->status.snapshot == status.snapshot && prepared_->view == view_ &&
               prepared_->surface.surfaceRevision == surfaceRevision_ && prepared_->viewport.x == viewport.x &&
               prepared_->viewport.y == viewport.y && prepared_->viewport.w == viewport.w &&
               prepared_->viewport.h == viewport.h && prepared_->pixelDensity == pixelDensity_ &&
               prepared_->inspectorVisible == inspectorVisible_ && prepared_->storageOperation == combined.operation;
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
    frame->storageOperation = combined.operation;

    if (status.snapshot && status.snapshot->sample && status.snapshot->sample->matter &&
        status.snapshot->sample->matter->fields) {
        const std::uint64_t revision = status.snapshot->sample->matter->fields->revision;
        if (cachedMapRunIdentity_ != status.runIdentity || cachedMapRevision_ != revision || !cachedSurfaceMap_) {
            cachedSurfaceMap_ = render::world::buildPlanetSurfaceMap(*status.snapshot);
            cachedMapRunIdentity_ = status.runIdentity;
            cachedMapRevision_ = revision;
        }
        if (cachedPointOfInterestRunIdentity_ != status.runIdentity || cachedPointOfInterestRevision_ != revision ||
            !cachedPointOfInterestCatalog_) {
            cachedPointOfInterestCatalog_ =
                std::make_shared<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog>(
                    engine::planetPointOfInterest::extractPlanetPointsOfInterest(*status.snapshot,
                                                                                 status.configuration.seed));
            cachedPointOfInterestRunIdentity_ = status.runIdentity;
            cachedPointOfInterestRevision_ = revision;
        }
        if (surface_.active) {
            synchronizeSurfaceWithSnapshot(*status.snapshot);
        }
        frame->surfaceMap = cachedSurfaceMap_;
        frame->pointOfInterestCatalog = cachedPointOfInterestCatalog_;
        frame->surface = surface_;
        frame->surface.surfaceRevision = surfaceRevision_;
        frame->spaceSky = evaluateSpaceSky(status.snapshot->sample->time, view_, surface_,
                                           status.snapshot->reference.meanSurfaceRadiusMeters);
        if (view_.selection) {
            frame->selection = engine::planetView::inspectPosition(*status.snapshot, view_.selection->positionMeters);
        }
    } else {
        frame->surface = surface_;
        frame->surface.surfaceRevision = surfaceRevision_;
        frame->spaceSky = evaluateSpaceSky({}, view_, surface_, 6.371e6);
    }

    prepared_ = frame;
    return frame;
}

} // namespace derivean::application
