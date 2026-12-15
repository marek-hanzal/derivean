#include "planet/service/LocalTerrainControl.hpp"

#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/LocalTerrainLighting.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <utility>

namespace derivean::application {
using engine::voxelCollision::CollisionStatus;

namespace {
bool covers(std::span<const engine::voxelStream::RegionCoordinate> sortedCoverage,
            std::span<const engine::voxelStream::RegionCoordinate> requiredRegions) {
    return std::ranges::all_of(requiredRegions, [sortedCoverage](auto coordinate) {
        return std::ranges::binary_search(sortedCoverage, coordinate);
    });
}

std::expected<render::VoxelLighting, std::string> flightLighting(const LocalTerrainFrame& frame,
                                                                 const LocalTerrainControl::Frame& previous) {
    const auto revision = engine::planetRun::describeRevision(*frame.snapshot);
    if (frame.flight->revision != revision) {
        return std::unexpected("The flight view and its light require the same committed snapshot.");
    }
    if (previous && previous->flight && previous->snapshot == frame.snapshot && previous->daylight == frame.daylight &&
        previous->lighting.distanceMeters > 0) {
        return previous->lighting;
    }
    // A single receiver shadow cannot represent the visible hemisphere. Each face has its own normal.
    const auto sample = engine::planetaryLight::evaluate(revision);
    if (!sample) {
        return std::unexpected(sample.error());
    }
    render::VoxelLighting result;
    result.towardLight = sample->light.towardStar;
    result.distanceMeters = sample->light.distanceMeters;
    result.irradianceWattsPerSquareMeter = frame.daylight ? sample->light.irradianceWattsPerSquareMeter : 0;
    result.reflectionExposure = render::stellarReflectionExposure;
    result.emissionOnly = !frame.daylight;
    return result;
}
} // namespace

void LocalTerrainControl::clearRequest() {
    flight_.reset();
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

std::optional<CollisionStatus> LocalTerrainControl::update(const Snapshot& snapshot, SDL_Rect viewport,
                                                           const std::optional<engine::camera::FlightState>& flight,
                                                           bool verifyEye) {
    if (requestedSnapshot_ && snapshot->runIdentity < requestedSnapshot_->runIdentity) {
        return CollisionStatus::invalid;
    }
    std::string projectionError;
    const bool switching = flight.has_value() != flight_.has_value();
    if (switching || (requestedSnapshot_ && requestedSnapshot_->runIdentity != snapshot->runIdentity)) {
        stream_->reset();
        clearRequest();
    }
    if (flight) {
        if (const auto changed = changeFlight(snapshot, viewport, *flight); !changed) {
            projectionError = changed.error();
        }
        const auto clearance = verifyEye ? std::optional{checkEye(snapshot, *flight)} : std::nullopt;
        publish(snapshot, std::move(projectionError), clearance);
        return clearance;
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
    return {};
}

void LocalTerrainControl::publish(const Snapshot& snapshot, std::string projectionError,
                                  std::optional<CollisionStatus> clearance) {
    auto flightSource = completeFlightSource_;
    // The old surface may still fill newly vacated space. Display-only pages can also
    // reach the eye before the matching Jolt window arrives, even outside S01 matter.
    if (flight_ && flightSource) {
        const bool stale = completeSnapshot_ != snapshot;
        const auto eye = stale ? checkEye(completeSnapshot_, engine::camera::flightState(*flight_)) : clearance;
        if ((stale && eye == CollisionStatus::hit) ||
            (eye == CollisionStatus::unavailable && !completeFlightTerrain_->pages.empty())) {
            flightSource.reset();
        }
    }
    const auto flightTerrain = flightSource ? completeFlightTerrain_ : nullptr;
    const bool withinWindow =
        flight_ ? flightSource && !flightPending_ : complete_ && covers(completeRegions_, visibleRegions_);
    const bool covered = flight_ ? flightSource != nullptr : projectionError.empty() && withinWindow;
    auto flight = flight_;
    if (flight && flightSource) {
        // Only the sample comes from the displayed terrain. Eye, basis and drawable always follow input.
        flight->revision = flightSource->view.revision;
    }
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
    if (frame_ && frame_->flightSource == flightSource && frame_->flightTerrain == flightTerrain &&
        frame_->phase == phase && frame_->requestedRevision == revision && frame_->snapshot == boundary &&
        frame_->terrain == terrain && frame_->flight == flight && frame_->projection == projection &&
        frame_->daylight == daylight_ && frame_->error == projectionError && !selectionChanged_) {
        return;
    }

    auto frame = std::make_shared<LocalTerrainFrame>();
    frame->phase = phase;
    frame->selectionIdentity = selectionIdentity_;
    frame->requestedRevision = revision;
    frame->snapshot = boundary;
    frame->flight = flight;
    frame->flightTerrain = flightTerrain;
    frame->flightSource = flightSource;
    frame->flightSurface = flightSource ? flightSource->surface : nullptr;
    frame->focusMeters =
        flight ? flight->eyeMeters : world::addVectors(camera_->surfaceMeters, camera_->focusOffsetMeters);
    frame->spanMeters = camera_->spanMeters;
    frame->daylight = daylight_;
    frame->terrain = terrain;
    frame->projection = projection;
    if (flight || projection) {
        const auto lighting = flight ? flightLighting(*frame, frame_)
                                     : localTerrainLighting(*boundary, *projection, daylight_,
                                                            covered ? completeAppearance_.terrain.get() : nullptr);
        if (!lighting) {
            frame->phase = LocalTerrainPhase::failed;
            projectionError = lighting.error();
            frame->flightTerrain.reset();
            frame->flightSource.reset();
            frame->flightSurface.reset();
            frame->terrain.reset();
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
