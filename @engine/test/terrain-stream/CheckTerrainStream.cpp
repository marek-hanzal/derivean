// 259 lines keep the publication sequences together with their shared snapshot fixture and worker barriers.
#include "terrain-stream/CheckTerrainStream.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "terrain-stream/CheckDistantSequence.hpp"
#include "terrain-stream/CheckFlightContinuation.hpp"
#include "terrain-stream/CheckSurfaceStream.hpp"
#include "terrain-stream/constant/CoverageBudget.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-control/IronMatter.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <atomic>
#include <future>
#include <numeric>
#include <thread>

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
    voxelControl::assignIron(points, 1000);
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateX += revision % 2 == 0 ? 2 : 0;
        }
    }
    const auto matter = checked(world::makeMatterView(points, revision, {{{-8, -8, -8}, {8, 8, 8}}, 1, 1000}));
    const auto material = voxelControl::ironColumn(matter);
    using Sample = seededPlanet::Store::Sample;
    const auto committed = std::make_shared<const Sample>(
        Sample{matter, simulation::time::deepTimeBoundary(revision - 1, 16).value(), {}});
    return std::make_shared<const planetRun::Snapshot>(
        identity, committed, planetRun::MaterialColumn::States(material->begin(), material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(points.size()), world::SurfaceReference{});
}

camera::FlightView project(const Snapshot& snapshot, double horizontal = 0) {
    return checked(camera::projectFlight({{horizontal, -1, 1}, {1, 0, 0}, {0, 0, 1}},
                                         planetRun::describeRevision(*snapshot), {0, 0, 1440, 900}));
}

terrainStream::TerrainStatus settled(TerrainStream& stream) {
    const auto limit = std::chrono::steady_clock::now() + 10s;
    for (;;) {
        auto result = stream.read();
        if (!result.pending && (!result.error.empty() ||
                                (result.frame && (result.frame->nativeRegions.empty() || result.frame->nativeFrame)))) {
            return result;
        }
        require(std::chrono::steady_clock::now() < limit, "flight publication timeout");
        std::this_thread::sleep_for(1ms);
    }
}

// Fix only the selected area. Exercise the production exterior, S09b native grid and Jolt on the same commits.
terrainDetail::Selection nearWindow(const Coverage& coverage, const camera::FlightView&,
                                    std::span<const voxelStream::RegionCoordinate>) {
    std::vector<std::size_t> visible(coverage.regions.size());
    std::iota(visible.begin(), visible.end(), 0);
    return {std::move(visible), {{0, 0, 0}, {1, 0, 0}}, 900, {{0, 0, 0}}};
}

void checkStanding() {
    std::atomic<unsigned> builds = 0;
    TerrainStream stream(
        [&](const Source& source, const Coverage* previous, std::stop_token) {
            ++builds;
            require(!previous || previous->source.revision.revision + 1 == source.revision.revision,
                    "worker lost the preceding complete coverage");
            return terrainDetail::buildCoverage(source, previous);
        },
        nearWindow);
    for (std::uint64_t revision = 1; revision <= 5; ++revision) {
        const auto snapshot = sample(revision);
        const auto view = project(snapshot);
        accept(stream.request(snapshot, view));
        const auto status = settled(stream);
        const auto& frame = status.frame;
        require(status.error.empty() && frame && frame->snapshot == snapshot && frame->view == view &&
                    frame->coverage->source == *voxelStream::sourceFrom(snapshot) && frame->nativeFrame &&
                    frame->nativeFrame->source == frame->coverage->source && frame->nativeFrame->collision,
                "stationary eye mixed terrain, time, source or collision");
        const double left = revision % 2 == 0 ? 2 : 0;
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
        for (const double location : {0.75, 2.75}) {
            const auto ray = frame->nativeFrame->collision->castRay({location, 0.5, 1.5}, {location, 0.5, 0.1});
            const bool occupied = (location < 2) == (revision % 2 == 1);
            require(ray.status ==
                        (occupied ? voxelCollision::CollisionStatus::hit : voxelCollision::CollisionStatus::clear),
                    "old or new support of moving control volume was stale");
        }
        accept(stream.request(snapshot, view));
        require(stream.read().frame == frame && !stream.read().pending, "paused observation scheduled new work");
        const auto movedView = project(snapshot, 0.125);
        accept(stream.request(snapshot, movedView));
        const auto moved = settled(stream);
        require(moved.error.empty() && moved.frame && moved.frame->snapshot == snapshot &&
                    moved.frame->view == movedView && moved.frame->surface,
                "camera-only movement failed to publish the requested view");
        require(moved.frame->coverage == frame->coverage && moved.frame->nativeFrame == frame->nativeFrame &&
                    moved.frame->surface->tiles == frame->surface->tiles && builds.load() == revision,
                "camera-only movement rebuilt an unchanged terrain window");
    }
}

void checkReplacement() {
    std::promise<void> blocked;
    std::promise<void> release;
    auto ready = release.get_future();
    std::atomic<bool> cancelled = false;
    TerrainStream stream(
        [&](const Source& source, const Coverage* previous, std::stop_token stop) {
            if (source.revision.runIdentity == 517 && source.revision.revision == 2) {
                blocked.set_value();
                ready.wait_for(10s);
                cancelled.store(stop.stop_requested());
            }
            require(source.revision.runIdentity == 517 || !previous, "new run inherited previous coverage");
            return terrainDetail::buildCoverage(source, previous);
        },
        nearWindow);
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
    TerrainStream stream(
        [&](const Source& source, const Coverage* previous, std::stop_token) {
            ++builds;
            if (!previous) {
                blocked.set_value();
                ready.wait_for(10s);
            } else {
                require(previous->source.revision.revision == 1, "continuous input starved the admitted frame");
            }
            return terrainDetail::buildCoverage(source, previous);
        },
        nearWindow);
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
    TerrainStream stream(
        [](const Source& source, const Coverage* previous, std::stop_token) {
            Coverage result = checked(terrainDetail::buildCoverage(source, previous));
            if (source.revision.revision == 2) {
                result.storageBytes = terrainStream::maximumCoverageBytes + 1;
            } else if (source.revision.revision == 3) {
                result.source = previous->source;
            }
            return result;
        },
        nearWindow);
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
