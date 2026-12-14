#include "CheckVoxelControls.hpp"
#include "IronMatter.hpp"
#include "StreamChecks.hpp"
#include "planet-run/RunExpectations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <future>

namespace derivean::engine::test::voxelControl {
namespace {
using namespace std::chrono_literals;
using planetChecks::accept;
using planetChecks::checked;
using voxelStream::RegionStream;
using voxelStream::Source;

constexpr std::array regions{voxelStream::RegionCoordinate{-1, 0, 0}, voxelStream::RegionCoordinate{0, 0, 0}};

struct CompletionGate {
    std::promise<bool> built;
    std::future<bool> builtSignal = built.get_future();
    std::promise<void> release;
    std::future<void> releaseSignal = release.get_future();
    std::atomic<bool> hold = false;
    std::atomic<bool> cancelled = false;

    bool pause(bool valid, std::stop_token stop) {
        built.set_value(valid);
        if (releaseSignal.wait_for(10s) != std::future_status::ready) {
            return false;
        }
        cancelled.store(stop.stop_requested());
        return true;
    }
};

Source source(const world::MatterView& matter, std::uint64_t step) {
    return {{501, matter->fields->revision, simulation::time::deepTimeBoundary(step, 8).value()},
            matter,
            ironColumn(matter)};
}

void checkSeam(const voxelStream::Frame& frame, bool hasRight, std::size_t regionCount = regions.size()) {
    using namespace voxelGrid;
    require(frame.regions.size() == regionCount && frame.metrics.readyRegionCount == regionCount && frame.collision,
            "seam frame was not published with both required regions and collision");
    for (const auto& entry : frame.regions) {
        require(entry.status == voxelStream::RegionStatus::ready && entry.product && entry.product->geometry,
                "the scene advertised a missing seam region as ready");
    }
    const auto geometryAt = [&](voxelStream::RegionCoordinate coordinate) -> const Geometry& {
        const auto entry = std::ranges::find(frame.regions, coordinate, &voxelStream::RegionEntry::coordinate);
        require(entry != frame.regions.end(), "the seam region disappeared from the requested window");
        return *entry->product->geometry;
    };
    const auto& left = geometryAt(regions[0]);
    const auto& right = geometryAt(regions[1]);
    require(left.matter == frame.source.matter && right.matter == frame.source.matter,
            "the two region geometries do not retain the same published S01 revision");
    const auto* leftVoxel = findVoxel(left, {-1, 0, 0});
    const auto* rightVoxel = findVoxel(right, {0, 0, 0});
    require(leftVoxel && hasFace(*leftVoxel, VoxelFace::positiveX) == !hasRight && (rightVoxel != nullptr) == hasRight,
            "occupancy or exposure was stale on a side of the revised seam");
    require(!rightVoxel || !hasFace(*rightVoxel, VoxelFace::negativeX), "the two occupied cubes show an internal wall");

    const world::Vector3Double start{0.25, 0.0625, 0.0625};
    const world::Vector3Double end{-0.25, 0.0625, 0.0625};
    const auto physical = checked(world::readSurfaceRay(frame.source.matter, start, {-1, 0, 0}));
    const auto collision = frame.collision->castRay(start, end);
    require(!physical.crossings.empty() && collision.status == voxelCollision::CollisionStatus::hit &&
                collision.contact,
            "missing matter or collision at the occupied side of the revised seam");
    const double expectedMeters = hasRight ? 0.125 : 0;
    compare(physical.crossings.front().positionMeters.coordinateX, expectedMeters, "revised seam S01 entry X [m]",
            1e-14);
    compare(collision.contact->positionMeters.coordinateX, expectedMeters, "revised seam Jolt entry X [m]", 4e-6);
    require(collision.contact->voxel == VoxelIndex{hasRight ? 0 : -1, 0, 0} &&
                collision.contact->face == VoxelFace::positiveX && !collision.contact->hasVerifiedSupport,
            "revised seam Jolt contact has the wrong identity or invented support");
    const auto section =
        checked(world::readSection(frame.source.matter, {{-0.125, 0.0625, 0}, {0.25, 0, 0}, {0, 0, 0.125}, false}));
    compare(simulation::test::componentArea(section, thermal::ironComponent), (hasRight ? 2 : 1) / 64.0,
            "revised seam S01 cut area [m²]", 1e-14);
}
} // namespace

void checkRevisionReplacement() {
    auto points = textureMixture();
    assignIron(points, 1000);
    const auto firstMatter = commit(points, {-0.125, 0, 0});
    const auto first = source(firstMatter, 0);
    std::erase_if(points, [](const auto& point) {
        return world::volumeBounds(point.extent).lowerMeters.coordinateX >= 0.125;
    });
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateX -= 0.125;
        }
    }
    auto secondMatter = firstMatter;
    accept(simulation::commitMatter(secondMatter, points, firstMatter->layout));
    const auto second = source(secondMatter, 1);
    require(second.revision.revision == first.revision.revision + 1, "test needs consecutive matter revisions");

    CompletionGate lateGeometry;
    CompletionGate lateCollision;
    std::atomic<bool> rebasedCollision = false;
    const auto library = voxelCollision::acquireJoltLibrary();
    const RegionStream::GeometryBuilder builder = [&](const Source& requested, voxelGrid::VoxelBox box,
                                                      std::stop_token stop) {
        auto candidate = voxelGrid::buildGeometry(requested.matter, box);
        if (requested == first && lateGeometry.hold.exchange(false) &&
            !lateGeometry.pause(candidate.has_value() && *candidate, stop)) {
            return decltype(candidate)(std::unexpected("old voxel geometry was not released"));
        }
        return candidate;
    };
    RegionStream stream(builder, [&](const Source& requested, std::span<const RegionStream::GeometryView> geometry,
                                     voxelGrid::VoxelIndex origin, std::stop_token stop) {
        auto candidate = voxelCollision::CollisionSnapshot::build(library, geometry, origin);
        if (requested == second && origin == voxelGrid::VoxelIndex{-32, 0, 0}) {
            rebasedCollision.store(candidate.has_value() && *candidate);
        }
        if (requested == first && lateCollision.hold.exchange(false) &&
            !lateCollision.pause(candidate.has_value() && *candidate, stop)) {
            return decltype(candidate)(std::unexpected("old Jolt snapshot was not released"));
        }
        return candidate;
    });
    accept(stream.request(first, 1, regions));
    const auto oldFrame = readyFrame(stream, first, 1);
    checkSeam(*oldFrame, true);
    stream.reset();
    lateGeometry.hold.store(true);
    accept(stream.request(first, 2, regions));
    require(lateGeometry.builtSignal.wait_for(10s) == std::future_status::ready && lateGeometry.builtSignal.get(),
            "replacement needs valid old voxel geometry at the publication gate");
    auto mismatched = second;
    mismatched.material = first.material;
    const auto beforeRejectedRequest = stream.read();
    const auto rejectedRequest = stream.request(mismatched, 2, regions);
    require(!rejectedRequest && stream.read() == beforeRejectedRequest,
            "a stale S04 column displaced the pending request for its own revision");
    accept(stream.request(second, 2, regions));
    const auto waiting = stream.read();
    lateGeometry.release.set_value();
    require(waiting && waiting->source == second && !waiting->collision && waiting->metrics.readyRegionCount == 0,
            "new source inherited geometry or collision from a previous revision");
    const auto newFrame = readyFrame(stream, second, 2);
    require(lateGeometry.cancelled.load(), "the previous revision completed late without a cancellation signal");
    checkSeam(*newFrame, false);

    // This time both old region products and the Jolt build have finished before replacement.
    lateCollision.hold.store(true);
    accept(stream.request(first, 3, regions));
    require(lateCollision.builtSignal.wait_for(10s) == std::future_status::ready && lateCollision.builtSignal.get(),
            "replacement needs a completed old Jolt snapshot at the publication gate");
    accept(stream.request(second, 3, regions));
    const auto beforeRelease = stream.read();
    lateCollision.release.set_value();
    require(beforeRelease && beforeRelease->source == second && !beforeRelease->collision &&
                beforeRelease->metrics.readyRegionCount == 0,
            "replacement of the old Jolt job inherited a region or collision");
    const auto afterRelease = readyFrame(stream, second, 3);
    require(lateCollision.cancelled.load(), "the old Jolt job completed late without a cancellation signal");
    checkSeam(*afterRelease, false);
    checkSeam(*oldFrame, true);

    // Extend the window west so the production worker anchors Jolt to X = -4 m instead of X = -2 m.
    constexpr std::array extended{voxelStream::RegionCoordinate{-2, 0, 0}, regions[0], regions[1]};
    accept(stream.request(second, 3, extended));
    const auto rebased = readyFrame(stream, second, 3);
    require(rebasedCollision.load() && rebased->metrics.reusedRegionCount == regions.size(),
            "the wider window did not rebase Jolt and reuse the two current seam regions");
    checkSeam(*rebased, false, extended.size());
    std::printf("[voxel-control] late revision %llu collision discarded | seam at X = 0 m | "
                "Jolt origin -2 to -4 m | geometry %.3f ms | Jolt %.3f ms\n",
                static_cast<unsigned long long>(first.revision.revision), afterRelease->metrics.geometryMilliseconds,
                afterRelease->metrics.collisionMilliseconds);
}
} // namespace derivean::engine::test::voxelControl
