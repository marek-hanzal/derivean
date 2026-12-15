#include "camera/fn/FlightProjection.hpp"
#include "camera/fn/SameFlightPose.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "terrain-stream/service/TerrainStreamState.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <stdexcept>

namespace derivean::engine::terrainStream {
namespace {
bool older(const planetRun::Revision& incoming, const planetRun::Revision& current) {
    if (incoming.runIdentity != current.runIdentity) {
        return incoming.runIdentity < current.runIdentity;
    }
    return incoming.revision < current.revision || incoming.time.elapsedSeconds < current.time.elapsedSeconds ||
           (incoming.time.mode == simulation::time::TimeMode::DeepTime &&
            current.time.mode == simulation::time::TimeMode::DayTime);
}
} // namespace

TerrainStream::TerrainStream(CoverageBuilder build) {
    if (!build) {
        throw std::invalid_argument("Flight terrain requires a coverage builder");
    }
    state = std::make_unique<State>(std::move(build));
}

TerrainStream::~TerrainStream() = default;

std::expected<void, std::string> TerrainStream::request(Snapshot snapshot, const camera::FlightView& view) {
    const std::lock_guard lock(state->mutex);
    auto& latest = state->latest;
    if (latest && latest->snapshot == snapshot && latest->view == view) {
        return {};
    }
    const auto source = voxelStream::sourceFrom(snapshot);
    if (!source || view.revision != source->revision || !camera::cameraRay(view, 0.5, 0.5)) {
        return std::unexpected("Flight view requires a matching committed snapshot and valid projection");
    }
    world::Vector3Double displacement{};
    if (latest) {
        if (older(view.revision, latest->view.revision) ||
            (latest->view.revision == view.revision && snapshot != latest->snapshot)) {
            return std::unexpected("Superseded or ambiguous flight terrain source");
        }
        if (latest->view.revision.runIdentity != view.revision.runIdentity) {
            state->discardExcept(nullptr);
        } else {
            displacement = world::subtractVectors(view.eyeMeters, latest->view.eyeMeters);
        }
    }
    latest = State::Request{std::move(snapshot), view, displacement};
    state->queued = true;
    state->error.clear();
    state->changed.notify_one();
    return {};
}

TerrainStatus TerrainStream::read() const {
    const std::lock_guard lock(state->mutex);
    auto& frame = state->frame;
    const bool pending = state->queued || state->active.has_value();
    if (frame && !frame->nativeFrame && !frame->nativeRegions.empty()) {
        const auto candidate = state->native.read();
        if (candidate && candidate->source == frame->coverage->source) {
            if (!pending && !candidate->error.empty()) {
                state->error = candidate->error;
            } else if (candidate->collision) {
                auto complete = std::make_shared<TerrainFrame>(*frame);
                complete->nativeFrame = candidate;
                frame = std::move(complete);
            }
        }
        if (!frame->nativeFrame && state->error.empty()) {
            return {frame, true, {}};
        }
    }
    return {frame, pending, state->error};
}

void TerrainStream::retainPose(const camera::FlightView& view) {
    const std::lock_guard lock(state->mutex);
    state->discardExcept(&view);
}

void TerrainStream::reset() {
    const std::lock_guard lock(state->mutex);
    state->discardExcept(nullptr);
}

TerrainStream::State::State(CoverageBuilder builder)
    : build(std::move(builder)), worker([this](std::stop_token shutdown) {
          work(shutdown);
      }) {
}

TerrainStream::State::~State() {
    const std::lock_guard lock(mutex);
    discardExcept(nullptr);
}

void TerrainStream::State::discardExcept(const camera::FlightView* retained) {
    // The active revision, queued request and visible frame can belong to three different poses.
    if (active && (!retained || !camera::sameFlightPose(active->view, *retained))) {
        active->cancellation.request_stop();
        active.reset();
    }
    if (!retained || (latest && !camera::sameFlightPose(latest->view, *retained))) {
        queued = false;
        latest.reset();
    }
    if (!retained || (frame && !camera::sameFlightPose(frame->view, *retained))) {
        native.reset();
        frame.reset();
        error.clear();
    }
}
} // namespace derivean::engine::terrainStream
