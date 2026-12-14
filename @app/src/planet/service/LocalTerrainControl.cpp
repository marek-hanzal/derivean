#include "planet/service/LocalTerrainControl.hpp"

#include "planet/fn/LocalTerrainRegions.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::application {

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
        stream_.emplace();
    }
    ++selectionIdentity_;
    clearRequest();
    daylight_ = daylight;
    return {};
}

LocalTerrainControl::Result LocalTerrainControl::changeCamera(const engine::voxelView::View& camera, SDL_Rect viewport) {
    auto projection = engine::voxelView::project(camera, viewport.w, viewport.h);
    if (!projection) {
        return std::unexpected(projection.error());
    }
    auto regions = localTerrainRegions(*projection);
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
    frame_.reset();
    requestedSnapshot_.reset();
    requestedSource_.reset();
    requestedRegions_.clear();
    requestError_.clear();
    observed_.reset();
    complete_.reset();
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
    if (!candidate || candidate == observed_ || candidate->selection != selectionIdentity_ ||
        !requestedSource_ || candidate->source != *requestedSource_) {
        return;
    }
    observed_ = candidate;
    if (candidate->collision) {
        complete_ = candidate;
        completeSnapshot_ = requestedSnapshot_;
        completeRegions_ = requestedRegions_;
        clearSelection();
    } else {
        requestError_ = candidate->error;
    }
}

void LocalTerrainControl::request(const Snapshot& snapshot) {
    observed_.reset();
    requestedSnapshot_ = snapshot;
    requestedSource_ = engine::voxelStream::sourceFrom(snapshot);
    requestedRegions_ = visibleRegions_;
    if (!requestedSource_) {
        requestError_ = "The committed snapshot has no local terrain source.";
        return;
    }
    const auto outcome = stream_->request(*requestedSource_, selectionIdentity_, requestedRegions_);
    requestError_ = outcome ? std::string{} : outcome.error();
}

void LocalTerrainControl::update(const Snapshot& snapshot, SDL_Rect viewport) {
    std::string projectionError;
    if (viewport.w != static_cast<int>(projection_->widthPixels) ||
        viewport.h != static_cast<int>(projection_->heightPixels)) {
        const auto resized = changeCamera(*camera_, viewport);
        if (!resized) {
            projectionError = resized.error();
        }
    }

    observeRequest();
    const bool settled = (observed_ && observed_->collision) || !requestError_.empty();
    // Finish one admitted revision before requesting the newest one. Continuous world commits
    // and camera edits cannot cancel every build before it has a chance to publish.
    const bool requestCoversView = std::ranges::includes(requestedRegions_, visibleRegions_);
    if (projectionError.empty() &&
        (!requestedSnapshot_ || (settled && (!requestCoversView || requestedSnapshot_ != snapshot)))) {
        request(snapshot);
        observeRequest();
    }

    publish(snapshot, std::move(projectionError));
}

void LocalTerrainControl::publish(const Snapshot& snapshot, std::string projectionError) {
    const bool covered = projectionError.empty() && complete_ && std::ranges::includes(completeRegions_, visibleRegions_);
    const auto terrain = covered ? complete_ : nullptr;
    const auto boundary = covered ? completeSnapshot_ : snapshot;
    const auto revision = snapshot->sample->matter->fields->revision;
    const auto projection = projectionError.empty() ? projection_ : nullptr;
    if (projectionError.empty() && std::ranges::includes(requestedRegions_, visibleRegions_)) {
        projectionError = requestError_;
    }
    const auto phase = covered              ? (boundary == snapshot ? LocalTerrainPhase::ready : LocalTerrainPhase::stale)
                       : projectionError.empty() ? LocalTerrainPhase::pending
                                                 : LocalTerrainPhase::failed;
    if (frame_ && frame_->phase == phase && frame_->requestedRevision == revision && frame_->snapshot == boundary &&
        frame_->terrain == terrain && frame_->projection == projection && frame_->daylight == daylight_ &&
        frame_->error == projectionError && !selectionChanged_) {
        return;
    }

    auto frame = std::make_shared<LocalTerrainFrame>();
    frame->phase = phase;
    frame->selectionIdentity = selectionIdentity_;
    frame->requestedRevision = revision;
    frame->snapshot = boundary;
    frame->focusMeters = world::addVectors(camera_->surfaceMeters, camera_->focusOffsetMeters);
    frame->spanMeters = camera_->spanMeters;
    frame->daylight = daylight_;
    frame->terrain = terrain;
    frame->projection = projection;
    if (covered) {
        frame->selection = selection_;
        frame->reading = reading_;
    }
    frame->error = std::move(projectionError);
    frame_ = std::move(frame);
    selectionChanged_ = false;
}

} // namespace derivean::application
