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

TerrainStream::TerrainStream(CoverageBuilder build, DetailSelector select) {
    if (!build || !select) {
        throw std::invalid_argument("Flight terrain requires coverage and detail operations");
    }
    state = std::make_unique<State>(std::move(build), std::move(select));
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
            state->clear();
        } else {
            displacement = world::subtractVectors(view.eyeMeters, latest->view.eyeMeters);
        }
    }
    latest = State::Request{std::move(snapshot), view, displacement, State::Clock::now()};
    state->queued = true;
    state->status.pending = true;
    state->status.error.clear();
    state->changed.notify_one();
    return {};
}

TerrainStatus TerrainStream::read() const {
    const std::lock_guard lock(state->mutex);
    state->refreshNative();
    auto result = state->status;
    if (result.frame && !result.frame->nativeFrame && !result.frame->nativeRegions.empty() && result.error.empty()) {
        result.pending = true;
    }
    return result;
}

void TerrainStream::retainPose(const camera::FlightView& view) {
    const std::lock_guard lock(state->mutex);
    // The active revision can still be building coverage while a newer request waits in latest.
    // The already published frame can belong to a third pose. Retire each independently.
    if (state->active && !camera::sameFlightPose(state->active->view, view)) {
        state->active->cancellation.request_stop();
    }
    if (state->latest && !camera::sameFlightPose(state->latest->view, view)) {
        state->queued = false;
        state->latest.reset();
    }
    if (state->status.frame && !camera::sameFlightPose(state->status.frame->view, view)) {
        state->native.reset();
        state->status = {};
    }
    state->status.pending = state->queued || (state->active && !state->active->cancellation.stop_requested());
}

void TerrainStream::reset() {
    const std::lock_guard lock(state->mutex);
    state->clear();
}

TerrainStream::State::State(CoverageBuilder builder, DetailSelector selector)
    : build(std::move(builder)), select(std::move(selector)), worker([this] {
          work();
      }) {
}

TerrainStream::State::~State() {
    {
        const std::lock_guard lock(mutex);
        closing = true;
        clear();
    }
    changed.notify_one();
}

void TerrainStream::State::clear() {
    if (active) {
        active->cancellation.request_stop();
    }
    queued = false;
    latest.reset();
    native.reset();
    status = {};
}

void TerrainStream::State::refreshNative() {
    if (!status.frame || status.frame->nativeFrame || status.frame->nativeRegions.empty()) {
        return;
    }
    const auto candidate = native.read();
    if (!candidate || candidate->source != status.frame->coverage->source) {
        return;
    }
    if (!candidate->error.empty()) {
        if (!status.pending) {
            status.error = candidate->error;
        }
        return;
    }
    if (candidate->collision) {
        auto next = std::make_shared<TerrainFrame>(*status.frame);
        next->nativeFrame = candidate;
        status.frame = std::move(next);
    }
}
} // namespace derivean::engine::terrainStream
