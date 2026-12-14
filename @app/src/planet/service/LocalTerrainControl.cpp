#include "planet/service/LocalTerrainControl.hpp"

#include "planet/fn/LocalTerrainLighting.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <utility>

namespace derivean::application {
namespace {
bool covers(std::span<const engine::voxelStream::RegionCoordinate> sortedCoverage,
            std::span<const engine::voxelStream::RegionCoordinate> requiredRegions) {
    return std::ranges::all_of(requiredRegions, [sortedCoverage](auto coordinate) {
        return std::ranges::binary_search(sortedCoverage, coordinate);
    });
}
} // namespace

const std::optional<engine::voxelView::View>& LocalTerrainControl::camera() const {
    return camera_;
}

LocalTerrainControl::Frame LocalTerrainControl::frame() const {
    return frame_;
}

LocalTerrainControl::Result LocalTerrainControl::enter(const engine::voxelView::View& camera, SDL_Rect viewport,
                                                       bool daylight) {
    auto changed = changeCamera(camera, viewport);
    if (!changed) {
        return changed;
    }
    if (stream_) {
        stream_->deactivate();
    } else {
        try {
            stream_.emplace();
        } catch (const std::exception& failure) {
            camera_.reset();
            projection_.reset();
            visibleRegions_.clear();
            return std::unexpected(failure.what());
        }
    }
    ++selectionIdentity_;
    clearRequest();
    daylight_ = daylight;
    return {};
}

LocalTerrainControl::Result LocalTerrainControl::changeCamera(const engine::voxelView::View& camera,
                                                              SDL_Rect viewport) {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("The local terrain viewport must have positive dimensions.");
    }
    auto projection = engine::voxelView::project(camera, static_cast<std::uint32_t>(viewport.w),
                                                 static_cast<std::uint32_t>(viewport.h));
    if (!projection) {
        return std::unexpected(projection.error());
    }
    auto regions =
        engine::voxelStream::regionsCovering(engine::voxelView::visibleBounds(*projection),
                                             world::addVectors(camera.surfaceMeters, camera.focusOffsetMeters));
    if (!regions) {
        return std::unexpected(regions.error());
    }
    projection_ = std::make_shared<const engine::voxelView::Projection>(*projection);
    visibleRegions_ = std::move(*regions);
    camera_ = camera;
    return {};
}

void LocalTerrainControl::setDaylight(bool daylight) {
    daylight_ = daylight;
}

void LocalTerrainControl::clearRequest() {
    flight_.reset();
    coveredFlight_.reset();
    if (flightStream_) {
        flightStream_->reset();
    }
    completeFlightSource_.reset();
    preparingFlightSource_.reset();
    completeFlightTerrain_.reset();
    flightPending_ = false;
    frame_.reset();
    requestedSnapshot_.reset();
    requestedSource_.reset();
    requestedRegions_.clear();
    requestError_.clear();
    observed_.reset();
    complete_.reset();
    completeAppearance_ = {};
    completeSnapshot_.reset();
    completeRegions_.clear();
    clearSelection();
}

void LocalTerrainControl::leave() {
    if (camera_) {
        stream_->deactivate();
        clearRequest();
        camera_.reset();
        projection_.reset();
        visibleRegions_.clear();
    }
}

void LocalTerrainControl::reset() {
    if (stream_) {
        stream_->reset();
    }
    clearRequest();
    camera_.reset();
    projection_.reset();
    visibleRegions_.clear();
}

void LocalTerrainControl::observeRequest() {
    const auto candidate = stream_->read();
    if (!candidate || candidate == observed_ || candidate->selection != selectionIdentity_ || !requestedSource_ ||
        candidate->source != *requestedSource_) {
        return;
    }
    observed_ = candidate;
    requestError_ = candidate->error;
}

void LocalTerrainControl::request(const Snapshot& snapshot) {
    observed_.reset();
    requestedSnapshot_ = snapshot;
    requestedSource_ = engine::voxelStream::sourceFrom(snapshot);
    requestedRegions_ = visibleRegions_;
    std::ranges::sort(requestedRegions_);
    if (!requestedSource_) {
        requestError_ = "The committed snapshot has no local terrain source.";
        return;
    }
    const auto outcome = stream_->request(*requestedSource_, selectionIdentity_, visibleRegions_);
    if (!outcome) {
        // The stream keeps its preceding publication after a rejected request.
        requestedSource_.reset();
        requestError_ = outcome.error();
    } else {
        requestError_.clear();
    }
}

void LocalTerrainControl::update(const Snapshot& snapshot, SDL_Rect viewport,
                                 const std::optional<engine::camera::FlightState>& flight) {
    if (requestedSnapshot_ && snapshot->runIdentity < requestedSnapshot_->runIdentity) {
        return;
    }
    std::string projectionError;
    const bool switching = flight.has_value() != flight_.has_value();
    if (switching || (requestedSnapshot_ && requestedSnapshot_->runIdentity != snapshot->runIdentity)) {
        stream_->reset();
        clearRequest();
    }
    if (flight) {
        finishAppearance();
        if (const auto changed = changeFlight(snapshot, viewport, *flight); !changed) {
            projectionError = changed.error();
        }
        publish(snapshot, std::move(projectionError));
        return;
    }
    if (switching || !std::cmp_equal(viewport.w, projection_->widthPixels) ||
        !std::cmp_equal(viewport.h, projection_->heightPixels)) {
        const auto resized = changeCamera(*camera_, viewport);
        if (!resized) {
            projectionError = resized.error();
        }
    }

    observeRequest();
    finishAppearance();
    startAppearance();
    const bool settled = (observed_ && observed_ == complete_) || !requestError_.empty();
    // Finish one admitted revision before requesting the newest one. Continuous world commits
    // and camera edits cannot cancel every build before it has a chance to publish.
    const bool requestCoversView = covers(requestedRegions_, visibleRegions_);
    if (projectionError.empty() &&
        (!requestedSnapshot_ || (settled && (!requestCoversView || requestedSnapshot_ != snapshot)))) {
        request(snapshot);
        observeRequest();
    }

    publish(snapshot, std::move(projectionError));
}

void LocalTerrainControl::publish(const Snapshot& snapshot, std::string projectionError) {
    const bool withinWindow = flight_
                                  ? completeFlightSource_ && completeFlightSource_->view == *flight_ && !flightPending_
                                  : complete_ && covers(completeRegions_, visibleRegions_);
    const bool covered = flight_ ? completeFlightSource_ != nullptr : projectionError.empty() && withinWindow;
    const auto flight = flight_ && covered ? std::optional{presentedFlight()} : flight_;
    const auto terrain = covered ? complete_ : nullptr;
    const auto boundary = covered ? completeSnapshot_ : snapshot;
    const auto revision = snapshot->sample->matter->fields->revision;
    const auto projection = projectionError.empty() && !flight ? projection_ : nullptr;
    if (projectionError.empty() && (flight_ || covers(requestedRegions_, visibleRegions_))) {
        projectionError = requestError_;
    }
    auto phase = LocalTerrainPhase::pending;
    if (!projectionError.empty()) {
        phase = LocalTerrainPhase::failed;
    } else if (covered) {
        phase = withinWindow && boundary == snapshot ? LocalTerrainPhase::ready : LocalTerrainPhase::stale;
    }
    if (frame_ && frame_->flightTerrain == completeFlightTerrain_ && frame_->phase == phase &&
        frame_->requestedRevision == revision && frame_->snapshot == boundary && frame_->terrain == terrain &&
        frame_->flight == flight && frame_->projection == projection && frame_->daylight == daylight_ &&
        frame_->error == projectionError && !selectionChanged_) {
        return;
    }

    auto frame = std::make_shared<LocalTerrainFrame>();
    frame->phase = phase;
    frame->selectionIdentity = selectionIdentity_;
    frame->requestedRevision = revision;
    frame->snapshot = boundary;
    frame->flight = flight;
    frame->flightTerrain = completeFlightTerrain_;
    frame->flightSurface = completeFlightSource_ ? completeFlightSource_->surface : nullptr;
    frame->focusMeters =
        flight ? flight->eyeMeters : world::addVectors(camera_->surfaceMeters, camera_->focusOffsetMeters);
    frame->spanMeters = camera_->spanMeters;
    frame->daylight = daylight_;
    frame->terrain = terrain;
    frame->projection = projection;
    if (projection) {
        const auto lighting = localTerrainLighting(*boundary, *projection, daylight_);
        if (!lighting) {
            frame->phase = LocalTerrainPhase::failed;
            projectionError = lighting.error();
        } else {
            frame->lighting = *lighting;
        }
        if (covered && lighting) {
            frame->appearance = completeAppearance_.terrain;
            frame->appearanceMilliseconds = completeAppearance_.milliseconds;
            frame->selection = selection_;
            frame->reading = reading_;
        }
    }
    frame->error = std::move(projectionError);
    frame_ = std::move(frame);
    selectionChanged_ = false;
}

} // namespace derivean::application
