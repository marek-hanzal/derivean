#include "terrain-stream/CheckTerrainStream.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "terrain-stream/constant/CoverageBudget.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include <atomic>
#include <future>

namespace derivean::engine::test {
namespace {
using namespace std::chrono_literals;
using planetChecks::accept;
using planetChecks::checked;
using terrainDetail::Coverage;
using terrainStream::TerrainStream;
using Snapshot = TerrainStream::Snapshot;
using voxelStream::Source;

Snapshot sample(std::uint64_t revision, std::uint64_t identity = 517) {
    auto points = voxelControl::slope();
    // Place either slope inside the same four-metre tile, clear of the neighbour halo.
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = world::addVectors(corner, {revision % 2 == 0 ? 2.5 : 0.5, 0.5, 0.5});
        }
    }
    return streamSnapshot(terrainChecks::makeSource(std::move(points), revision, 1000), identity);
}

camera::FlightView project(const Snapshot& snapshot, double horizontal = 0) {
    return checked(camera::projectFlight({{2 + horizontal, -2, 0.75}, {1, 0, 0}, {0, 0, 1}},
                                         planetRun::describeRevision(*snapshot), {0, 0, 1440, 900}));
}

void checkStanding() {
    std::atomic<unsigned> builds = 0;
    TerrainStream stream([&](const Source& source, const Coverage* previous, std::stop_token) {
        ++builds;
        require(!previous || previous->source.revision.revision + 1 == source.revision.revision,
                "worker lost the preceding complete coverage");
        return terrainDetail::buildCoverage(source, previous);
    });
    for (std::uint64_t revision = 1; revision <= 5; ++revision) {
        const auto snapshot = sample(revision);
        const auto view = project(snapshot);
        const auto frame = receive(stream, snapshot, view);
        require(frame->nativeFrame && frame->nativeFrame->source == frame->coverage->source &&
                    frame->nativeFrame->collision,
                "stationary eye mixed terrain, time, source or collision");
        const double left = revision % 2 == 0 ? 2.5 : 0.5;
        require(frame->visibleRegions.size() == 1 && frame->coverage->regions.size() == 1 &&
                    frame->coverage->regions.front()->bounds.lowerMeters.coordinateX == left &&
                    frame->coverage->regions.front()->bounds.upperMeters.coordinateX == left + 1,
                "distant geometry retained a vacated region or omitted the new one");
        require(frame->surface && frame->surface->tiles.size() == 1 && frame->surface->faceCount > 0 &&
                    frame->surface->tiles.front()->source == frame->coverage->source &&
                    std::ranges::all_of(frame->surface->tiles.front()->geometry->cells,
                                        [left](const auto& cell) {
                                            return cell.offsetX >= left * voxelGrid::VoxelsPerMeter &&
                                                   cell.offsetX < (left + 1) * voxelGrid::VoxelsPerMeter;
                                        }),
                "native display faces survived at the wrong end of a move");
        for (const double location : {1.25, 3.25}) {
            const auto ray = frame->nativeFrame->collision->castRay({location, 1, 1.875}, {location, 1, 0.625});
            const bool occupied = (location < 2) == (revision % 2 == 1);
            require(ray.status ==
                        (occupied ? voxelCollision::CollisionStatus::hit : voxelCollision::CollisionStatus::clear),
                    "old or new support of moving control volume was stale");
        }
        accept(stream.request(snapshot, view));
        require(stream.read().frame == frame && !stream.read().pending, "paused observation scheduled new work");
        const auto moved = receive(stream, snapshot, project(snapshot, 0.125));
        require(moved->surface && moved->coverage == frame->coverage && moved->nativeFrame == frame->nativeFrame &&
                    moved->surface->tiles == frame->surface->tiles && builds.load() == revision,
                "camera-only movement rebuilt an unchanged terrain window");
    }
}

void checkReplacement() {
    std::promise<void> blocked;
    std::promise<void> release;
    auto ready = release.get_future();
    std::atomic<bool> cancelled = false;
    TerrainStream stream([&](const Source& source, const Coverage* previous, std::stop_token stop) {
        if (source.revision.runIdentity == 517 && source.revision.revision == 2) {
            blocked.set_value();
            ready.wait_for(10s);
            cancelled.store(stop.stop_requested());
        }
        require(source.revision.runIdentity == 517 || !previous, "new run inherited previous coverage");
        return terrainDetail::buildCoverage(source, previous);
    });
    const auto first = sample(1);
    const auto second = sample(2);
    const auto restored = sample(1, 518);
    accept(stream.request(first, project(first)));
    const auto initial = settled(stream);
    accept(stream.request(second, project(second)));
    require(blocked.get_future().wait_for(10s) == std::future_status::ready, "missing delayed old run");
    require(initial.frame && stream.read().frame == initial.frame && stream.read().pending,
            "lost complete fallback during loading");
    const auto restoredView = project(restored);
    accept(stream.request(restored, restoredView));
    require(!stream.read().frame && !stream.request(first, project(first)) &&
                !stream.request(restored, project(second)),
            "stale or mismatched run displaced a restoration");
    release.set_value();
    const auto result = settled(stream);
    require(cancelled.load() && result.error.empty() && result.frame && result.frame->snapshot == restored &&
                result.frame->view == restoredView && result.frame->nativeFrame &&
                result.frame->nativeFrame->source.material.get() == &restored->material,
            "late worker contaminated restored run");
    stream.reset();
    require(!stream.read().frame && !stream.read().pending, "reset kept a publication");
}

void checkContinuous() {
    std::promise<void> blocked;
    std::promise<void> release;
    auto ready = release.get_future();
    std::atomic<unsigned> builds = 0;
    TerrainStream stream([&](const Source& source, const Coverage* previous, std::stop_token) {
        ++builds;
        if (!previous) {
            blocked.set_value();
            ready.wait_for(10s);
        } else {
            require(previous->source.revision.revision == 1, "continuous input starved the admitted frame");
        }
        return terrainDetail::buildCoverage(source, previous);
    });
    const auto first = sample(1);
    accept(stream.request(first, project(first)));
    require(blocked.get_future().wait_for(10s) == std::future_status::ready, "worker did not begin initial frame");
    for (std::uint64_t revision = 2; revision < 8; ++revision) {
        const auto snapshot = sample(revision);
        accept(stream.request(snapshot, project(snapshot)));
    }
    const auto last = sample(8);
    const auto lastView = project(last);
    accept(stream.request(last, lastView));
    release.set_value();
    const auto result = settled(stream);
    const auto& frame = result.frame;
    const auto source = voxelStream::sourceFrom(last).value();
    require(result.error.empty() && frame && frame->snapshot == last && frame->view == lastView && frame->coverage &&
                frame->coverage->source == source && frame->nativeFrame && frame->nativeFrame->source == source &&
                builds.load() == 2,
            "worker queued history instead of the newest confirmed snapshot");
}

void checkDeparture() {
    TerrainStream stream;
    std::weak_ptr<const planetRun::Snapshot> left;
    {
        const auto first = sample(1);
        left = first;
        accept(stream.request(first, project(first)));
        const auto initial = settled(stream);
        require(initial.frame && initial.frame->nativeFrame && initial.frame->nativeFrame->collision,
                "departure requires a complete native starting window");
    }
    const auto second = sample(2);
    accept(stream.request(second, project(second, 1000)));
    const auto distant = settled(stream);
    require(distant.frame && distant.frame->snapshot == second && distant.frame->nativeRegions.empty() &&
                left.expired(),
            "a distant committed revision pinned the previous native source");
}

void checkRejection() {
    TerrainStream stream([](const Source& source, const Coverage* previous, std::stop_token) {
        Coverage result = checked(terrainDetail::buildCoverage(source, previous));
        if (source.revision.revision == 2) {
            result.storageBytes = terrainStream::maximumCoverageBytes + 1;
        } else if (source.revision.revision == 3) {
            result.source = previous->source;
        }
        return result;
    });
    const auto first = sample(1);
    accept(stream.request(first, project(first)));
    const auto initial = settled(stream);
    for (const auto& snapshot : {sample(2), sample(3)}) {
        accept(stream.request(snapshot, project(snapshot)));
        const auto rejected = settled(stream);
        require(!rejected.error.empty() && initial.frame && rejected.frame == initial.frame &&
                    !stream.request(first, project(first)),
                "oversized, mismatched or older data replaced the fallback");
    }
}
} // namespace

void checkTerrainStream() {
    checkStanding();
    checkReplacement();
    checkRejection();
    checkDeparture();
    checkContinuous();
    checkDistantSequence();
    checkSurfaceStream();
    checkFlightContinuation();
}
} // namespace derivean::engine::test
