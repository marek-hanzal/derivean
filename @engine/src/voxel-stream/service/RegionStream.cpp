#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/service/RegionStreamState.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::engine::voxelStream {
namespace {
bool matchesArea(const Frame& frame, std::span<const RegionCoordinate> regions) {
    return frame.regions.size() == regions.size() && std::ranges::all_of(frame.regions, [regions](const auto& entry) {
               return std::ranges::contains(regions, entry.coordinate);
           });
}

std::expected<void, std::string> validate(const Source& source, std::span<const RegionCoordinate> regions,
                                          std::span<const RegionCoordinate> ahead) {
    if (!source.matter || !source.matter->fields || !source.material ||
        source.revision.revision != source.matter->fields->revision ||
        !source.material->belongsTo(source.matter->fields)) {
        return std::unexpected("Local terrain requires matched committed matter, revision and material");
    }
    if (regions.empty() || regions.size() > maximumRequestedRegions || ahead.size() > maximumAheadRegions) {
        return std::unexpected("Local terrain request is outside the region budget");
    }
    for (std::size_t regionNumber = 0; regionNumber < regions.size(); ++regionNumber) {
        const auto coordinate = regions[regionNumber];
        if (!regionBox(coordinate) || std::ranges::contains(regions.first(regionNumber), coordinate)) {
            return std::unexpected("Invalid or repeated local terrain region");
        }
    }
    for (std::size_t index = 0; index < ahead.size(); ++index) {
        if (!regionBox(ahead[index]) || std::ranges::contains(regions, ahead[index]) ||
            std::ranges::contains(ahead.first(index), ahead[index])) {
            return std::unexpected("Invalid or repeated speculative terrain region");
        }
    }
    return {};
}
} // namespace

RegionStream::RegionStream(GeometryBuilder geometryBuilder, CollisionBuilder collisionBuilder) {
    if (!geometryBuilder || !collisionBuilder) {
        throw std::invalid_argument("Local terrain requires geometry and collision builders");
    }
    state = std::make_unique<State>(std::move(geometryBuilder), std::move(collisionBuilder));
}

RegionStream::~RegionStream() = default;

std::expected<void, std::string> RegionStream::request(Source source, std::uint64_t selection,
                                                       std::span<const RegionCoordinate> regions,
                                                       std::span<const RegionCoordinate> ahead) {
    if (auto validity = validate(source, regions, ahead); !validity) {
        return validity;
    }

    std::list<State::CachedRegion> retired;
    const std::lock_guard lock(state->mutex);
    if (state->cacheSource && source.revision.runIdentity < state->cacheSource->revision.runIdentity) {
        return std::unexpected("Superseded local terrain run");
    }
    const bool sameSelection = state->frame && state->frame->source == source && state->frame->selection == selection;
    if (sameSelection && matchesArea(*state->frame, regions)) {
        if (state->frame->collision && state->activeRegion && !std::ranges::contains(ahead, *state->activeRegion)) {
            state->stopWork();
        }
        if (!state->frame->collision &&
            !std::ranges::equal(state->frame->regions, regions, {}, &RegionEntry::coordinate)) {
            auto reordered = std::make_shared<Frame>(*state->frame);
            for (std::size_t index = 0; index < regions.size(); ++index) {
                reordered->regions[index] =
                    *std::ranges::find(state->frame->regions, regions[index], &RegionEntry::coordinate);
            }
            state->frame = std::move(reordered);
        }
        if (!std::ranges::equal(state->ahead, ahead)) {
            state->planAhead(ahead);
            state->changed.notify_one();
        }
        return {};
    }

    state->planAhead(ahead);
    auto next = std::make_shared<Frame>(Frame{std::move(source), selection, {}, {}, {}, {}});
    next->regions.reserve(regions.size());
    state->requestedAt = State::Clock::now();
    if (!sameSelection || !state->activeRegion || !std::ranges::contains(regions, *state->activeRegion)) {
        state->stopWork();
    }
    if (state->cacheSource != next->source) {
        retired.splice(retired.end(), state->cache);
        state->cacheBytes = 0;
        state->cacheSource = next->source;
    }
    for (const auto coordinate : regions) {
        auto& entry = next->regions.emplace_back(RegionEntry{coordinate, RegionStatus::pending, {}, {}});
        const auto cached = std::ranges::find(state->cache, coordinate, &State::CachedRegion::coordinate);
        if (cached != state->cache.end()) {
            state->markReady(*next, entry, cached->product, true);
            state->cache.splice(state->cache.end(), state->cache, cached);
        }
    }
    state->frame = std::move(next);
    state->changed.notify_one();
    return {};
}

RegionStream::FrameHandle RegionStream::read() const {
    const std::lock_guard lock(state->mutex);
    return state->frame;
}

void RegionStream::deactivate() {
    const std::lock_guard lock(state->mutex);
    state->stopWork();
    state->frame.reset();
    state->ahead.clear();
}

void RegionStream::reset() {
    std::list<State::CachedRegion> retired;
    const std::lock_guard lock(state->mutex);
    state->stopWork();
    state->frame.reset();
    state->ahead.clear();
    state->cacheSource.reset();
    retired.splice(retired.end(), state->cache);
    state->cacheBytes = 0;
}
} // namespace derivean::engine::voxelStream
