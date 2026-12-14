#include "CheckVoxelControls.hpp"
#include "IronMatter.hpp"
#include "StreamChecks.hpp"
#include "planet-run/RunExpectations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include <atomic>
#include <future>

namespace derivean::engine::test::voxelControl {
namespace {
using namespace std::chrono_literals;
using planetChecks::accept;
using planetChecks::checked;
using voxelStream::RegionStream;
using voxelStream::Source;

Source source(const world::MatterView& matter, std::uint64_t step) {
    return {{501, matter->fields->revision, simulation::time::deepTimeBoundary(step, 8).value()},
            matter,
            ironColumn(matter)};
}

void checkSeam(const voxelStream::Frame& frame, bool hasRight) {
    using namespace voxelGrid;
    require(frame.regions.size() == 2 && frame.metrics.readyRegionCount == 2 && frame.collision,
            "seam frame was not published with both required regions and collision");
    for (const auto& entry : frame.regions) {
        require(entry.status == voxelStream::RegionStatus::ready && entry.product && entry.product->geometry,
                "the scene advertised a missing seam region as ready");
    }
    const auto& left = *frame.regions.at(0).product->geometry;
    const auto& right = *frame.regions.at(1).product->geometry;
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

    std::atomic<bool> delayOld = false;
    std::atomic<bool> oldWasCancelled = false;
    std::promise<bool> oldBuilt;
    auto oldBuiltSignal = oldBuilt.get_future();
    std::promise<void> releaseOld;
    auto releaseSignal = releaseOld.get_future();
    const auto library = voxelCollision::acquireJoltLibrary();
    const RegionStream::GeometryBuilder builder = [&](const Source& requested, voxelGrid::VoxelBox box,
                                                      std::stop_token stop) {
        auto candidate = voxelGrid::buildGeometry(requested.matter, box);
        if (requested == first && delayOld.exchange(false)) {
            oldBuilt.set_value(candidate.has_value() && *candidate);
            if (releaseSignal.wait_for(10s) != std::future_status::ready) {
                return decltype(candidate)(std::unexpected("old voxel geometry was not released"));
            }
            oldWasCancelled.store(stop.stop_requested());
        }
        return candidate;
    };
    RegionStream stream(builder, [library](const Source&, std::span<const RegionStream::GeometryView> regions,
                                           voxelGrid::VoxelIndex origin, std::stop_token) {
        return voxelCollision::CollisionSnapshot::build(library, regions, origin);
    });
    constexpr std::array regions{voxelStream::RegionCoordinate{-1, 0, 0}, voxelStream::RegionCoordinate{0, 0, 0}};
    accept(stream.request(first, 1, regions));
    const auto oldFrame = readyFrame(stream, first, 1);
    checkSeam(*oldFrame, true);
    stream.reset();
    delayOld.store(true);
    accept(stream.request(first, 2, regions));
    require(oldBuiltSignal.wait_for(10s) == std::future_status::ready,
            "the previous revision did not reach its release gate");
    require(oldBuiltSignal.get(), "the previous revision must finish building valid geometry before replacement");
    accept(stream.request(second, 2, regions));
    const auto waiting = stream.read();
    require(waiting && waiting->source == second && !waiting->collision && waiting->metrics.readyRegionCount == 0,
            "new source inherited geometry or collision from a previous revision");
    releaseOld.set_value();
    const auto newFrame = readyFrame(stream, second, 2);
    require(oldWasCancelled.load(), "the previous revision completed late without a cancellation signal");
    checkSeam(*newFrame, false);
    checkSeam(*oldFrame, true);
}
} // namespace derivean::engine::test::voxelControl
