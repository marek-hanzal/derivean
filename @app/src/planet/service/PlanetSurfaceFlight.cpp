#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"
#include "voxel-render/fn/FitFlightTerrain.hpp"
#include "voxel-view/fn/FlightSafety.hpp"

namespace derivean::application {
namespace {
using engine::voxelView::Ray;

PlanetControl::Result verifyArrival(const SurfaceFlight& request, const LocalTerrainFrame& local, unsigned width,
                                    unsigned height) {
    if (!hasFlightImage(local) || !local.appearance || !local.flightSource ||
        local.flightSource->nativeFrame != local.terrain || local.snapshot != request.source ||
        local.flightSource->view != *local.flight ||
        engine::camera::flightState(*local.flight) != request.target.flight ||
        render::fitFlightTerrain(local.flightTerrain, *local.flight, width, height) != local.flightTerrain) {
        return std::unexpected("Native terrain is unavailable for the destination view.");
    }
    using engine::voxelCollision::CollisionStatus;
    const auto clearance = engine::voxelView::checkFlightTarget(*local.snapshot, *local.flightSource, request.target);
    if (clearance != CollisionStatus::clear) {
        return std::unexpected(clearance == CollisionStatus::hit ? "There is no room in front of this surface."
                                                                 : "Cannot confirm clearance at the destination.");
    }
    // A native wall in the collision mesh may still be hidden by another page in the composite.
    const auto ray = engine::camera::cameraRay(*local.flight, 0.5, 0.5);
    if (!ray || !readLocalTerrainRay(local, *ray).selection.contact) {
        return std::unexpected("The target wall is not visible from the destination.");
    }
    return {};
}
} // namespace

PlanetControl::Result PlanetControl::requestSurfaceFlight() {
    // Even an unsuccessful replacement must revoke the previous prepared result.
    rejectSurfaceFlight("Replaced by another surface request.");
    surfaceFlight_.reset();
    if (helpVisible_) {
        return std::unexpected("Close the guide before flying to a surface.");
    }
    const auto* displayed = presented();
    const auto current = read();
    if (!displayed || !current.snapshot || displayed->status.snapshot != current.snapshot ||
        current.runIdentity != viewRunIdentity_ || displayed->status.runIdentity != current.runIdentity) {
        return std::unexpected("Wait for the current planet to appear before flying to its surface.");
    }
    Ray ray{};
    engine::camera::FlightState previous{};
    if (mapActive()) {
        const auto mapped = requestMapSurfaceTarget(*displayed, current);
        if (!mapped) {
            return std::unexpected(mapped.error());
        }
        const auto& pick = mapped->pickRay;
        const auto& selection = view_.selection;
        if (view_.section || !selection || !selection->surfaceRay ||
            selection->positionMeters != mapped->positionMeters || selection->anchorMeters != mapped->positionMeters ||
            selection->surfaceRay->originMeters != pick.originMeters ||
            selection->surfaceRay->direction != pick.direction) {
            return std::unexpected("Wait for the current map selection to appear.");
        }
        ray = {pick.originMeters, {}, pick.direction, displayed->projection->camera.depthMeters};
        if (flight_) {
            previous = *flight_;
        } else {
            const auto initial =
                engine::camera::beginFlight(*localTerrain_.camera(), current.snapshot->reference.centerOfMassMeters);
            if (!initial) {
                return std::unexpected(initial.error());
            }
            previous = *initial;
        }
    } else {
        const auto& local = displayed->localTerrain;
        if (!flightActive() || !local || !hasFlightImage(*local) || local->snapshot != current.snapshot) {
            return std::unexpected("Wait for a flight image before using the crosshair.");
        }
        const auto center = engine::camera::cameraRay(*local->flight, 0.5, 0.5);
        if (!center) {
            return std::unexpected(center.error());
        }
        ray = *center;
        previous = engine::camera::flightState(*local->flight);
    }
    const auto target = engine::voxelView::findFlightTarget(*current.snapshot, ray, previous);
    if (!target) {
        return std::unexpected(target.error());
    }
    auto departure = displayed->localTerrain;
    if (!mapActive()) {
        if (!showsFlightSurface(*departure->flightTerrain, ray, target->crossing)) {
            return std::unexpected("Wait for the surface under the crosshair to appear.");
        }
        flight_ = previous;
        // A resize must not replace the submitted image with newly completed, unchecked terrain.
        const auto area = viewport();
        if (!SDL_RectsEqual(&area, &displayed->viewport)) {
            auto resized = std::make_shared<LocalTerrainFrame>(*departure);
            resized->flight->viewport = {static_cast<std::uint32_t>(area.x), static_cast<std::uint32_t>(area.y),
                                         static_cast<std::uint32_t>(area.w), static_cast<std::uint32_t>(area.h)};
            departure = std::move(resized);
        }
    }
    surfaceFlight_ =
        SurfaceFlight{++nextSurfaceFlight_, submittedFrameNumber_, ray, *target, current.snapshot, departure};
    prepared_.reset();
    return {};
}

SDL_Rect PlanetControl::arrivalViewport() const {
    return mapActive() ? ui::planetViewport(widthPixels_, heightPixels_, pixelDensity_, map_.inactiveInspectorVisible)
                       : viewport();
}

bool PlanetControl::prepareSurfaceFlight(const LocalTerrainControl::Snapshot& snapshot) {
    auto& request = *surfaceFlight_;
    if (snapshot != request.source) {
        rejectSurfaceFlight("The planet changed before the destination was ready.");
        return false;
    }
    if (request.arrival) {
        return true;
    }
    // Only the stream sees the requested eye until the complete image is submitted.
    localTerrain_.update(snapshot, arrivalViewport(), request.target.flight);
    const auto candidate = localTerrain_.frame();
    if (candidate->phase == LocalTerrainPhase::failed) {
        rejectSurfaceFlight(candidate->error);
        return false;
    }
    if (candidate->phase == LocalTerrainPhase::ready) {
        if (auto result = verifyArrival(request, *candidate, widthPixels_, heightPixels_); !result) {
            rejectSurfaceFlight(result.error());
            return false;
        }
        request.arrival = candidate;
        prepared_.reset();
    }
    return true;
}

void PlanetControl::rejectSurfaceFlight(std::string error) {
    if (surfaceFlight_ && surfaceFlight_->source) {
        surfaceFlight_->error = std::move(error);
        surfaceFlight_->source.reset();
        surfaceFlight_->departure.reset();
        surfaceFlight_->arrival.reset();
        prepared_.reset();
        if (flightActive()) {
            localTerrain_.update(read().snapshot, viewport(), flight_);
        }
    }
}

void PlanetControl::finishSurfaceFlight() {
    if (mapActive()) {
        map_.observer.reset();
        std::swap(view_, *map_.inactiveView);
        std::swap(inspectorVisible_, map_.inactiveInspectorVisible);
    }
    flight_ = surfaceFlight_->target.flight;
    clearedFlightRevision_ = surfaceFlight_->target.revision.revision;
    surfaceFlight_->source.reset();
    surfaceFlight_->departure.reset();
    surfaceFlight_->arrival.reset();
}
} // namespace derivean::application
