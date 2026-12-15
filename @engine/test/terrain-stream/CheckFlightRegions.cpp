#include "terrain-stream/CheckFlightRegions.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-control/IronMatter.hpp"
#include "voxel-control/StreamChecks.hpp"
#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/PlanFlightRegions.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <atomic>
#include <cstdio>
#include <future>
#include <limits>
#if defined(__APPLE__)
#include <pthread/qos.h>
#endif

namespace derivean::engine::test {
namespace {
using namespace std::chrono_literals;
using planetChecks::accept;
using planetChecks::checked;
using voxelStream::RegionCoordinate;
using voxelStream::RegionStream;
using voxelStream::Source;

constexpr RegionCoordinate west{-1, 0, 0}, east{0, 0, 0};
constexpr std::array visible{west, east};
constexpr world::Vector3Double eyeMeters{0, 1, 1};

void checkPriority() {
    const auto stationary = checked(voxelStream::planFlightRegions(visible, eyeMeters, {}));
    const auto forward = checked(voxelStream::planFlightRegions(visible, eyeMeters, {1, 0, 0}));
    const auto reverse = checked(voxelStream::planFlightRegions(visible, eyeMeters, {-1, 0, 0}));
    require(stationary.ahead.empty() && forward.visible.front() == east && reverse.visible.front() == west &&
                forward.ahead == std::vector<RegionCoordinate>{{1, 0, 0}} &&
                reverse.ahead == std::vector<RegionCoordinate>{{-2, 0, 0}},
            "flight priority did not reverse at X=0");
    const auto cube = checked(voxelStream::regionsCovering({{-4, -4, -4}, {6, 6, 6}}, eyeMeters));
    const auto diagonal = checked(voxelStream::planFlightRegions(cube, eyeMeters, {1, -1, 1}));
    require(diagonal.visible.size() == voxelStream::maximumRequestedRegions &&
                diagonal.ahead.size() == voxelStream::maximumAheadRegions &&
                std::ranges::all_of(diagonal.ahead,
                                    [](auto region) {
                                        return region.coordinateX == 3 || region.coordinateY == -3 ||
                                               region.coordinateZ == 3;
                                    }),
            "diagonal prefetch exceeded the forward face budget");
    require(!voxelStream::planFlightRegions(std::array{west, west}, eyeMeters, {}) &&
                !voxelStream::planFlightRegions(visible, eyeMeters, {0, 0, std::numeric_limits<double>::infinity()}),
            "invalid flight input accepted");
}

void checkEviction(const Source& source) {
    RegionStream stream;
    std::weak_ptr<const voxelStream::RegionProduct> oldest;
    std::size_t hits = 0;
    std::size_t peak = 0;
    // Each successive slab visits 64 disjoint regions, 192 total for a 157-entry cache.
    for (const int slab : {0, 1, 2, 1, 0, 1, 2, 1, 0}) {
        const double start = 10.0 + slab * 8;
        const auto coordinates =
            checked(voxelStream::regionsCovering({{start, 0, 0}, {start + 8, 8, 8}}, {start, 0, 0}));
        accept(stream.request(source, 1, coordinates));
        const auto frame = voxelControl::readyFrame(stream, source, 1);
        require(frame->regions.size() == 64 && frame->metrics.geometryBytes <= voxelStream::maximumGeometryBytes,
                "slab exceeded the native working set");
        if (slab == 0) {
            oldest = frame->regions.front().product;
        } else if (slab == 2) {
            require(oldest.expired(), "the cache pinned the oldest of 192 visited regions");
        }
        hits += frame->metrics.reusedRegionCount;
        peak = std::max(peak, frame->metrics.geometryBytes);
    }
    // Each of three reversals hits all 64 centre cells plus 29 cells from the opposite slab.
    const std::size_t expectedHits = 3 * (64 + voxelStream::maximumCachedRegions - 128);
    require(hits == expectedHits, std::format("two round trips reused {} regions, expected {}", hits, expectedHits));
    stream.reset();
    require(oldest.expired(), "reset pinned a native product");
    std::printf("[flight-stream] 2 round trips | 576 requests | %zu hits | peak visible %zu bytes\n", hits, peak);
}

void checkSpeculation(const Source& source) {
    std::promise<void> blocked;
    std::promise<void> release;
    auto ready = release.get_future();
    std::atomic<bool> cancelled = false;
#if defined(__APPLE__)
    std::atomic<unsigned> prefetchPriority = 0, visiblePriority = 0, collisionPriority = 0;
#endif
    const auto library = voxelCollision::acquireJoltLibrary();
    constexpr std::array ahead{RegionCoordinate{1, 0, 0}, RegionCoordinate{2, 0, 0}};
    constexpr std::array reverse{RegionCoordinate{-2, 0, 0}};
    const auto delayed = *voxelStream::regionBox(ahead.back());
    RegionStream stream(
        [&](const Source& requested, voxelGrid::VoxelBox box, std::stop_token stop) {
            auto result = voxelGrid::buildGeometry(requested.matter, box);
#if defined(__APPLE__)
            if (box == delayed) {
                if (cancelled.load()) {
                    visiblePriority = qos_class_self();
                } else {
                    prefetchPriority = qos_class_self();
                }
            }
#endif
            if (box == delayed && !cancelled.load()) {
                blocked.set_value();
                ready.wait_for(10s);
                cancelled.store(stop.stop_requested());
            }
            return result;
        },
        [&](const Source&, std::span<const RegionStream::GeometryView> regions, voxelGrid::VoxelIndex origin,
            std::stop_token) {
#if defined(__APPLE__)
            collisionPriority = qos_class_self();
#endif
            return voxelCollision::CollisionSnapshot::build(library, regions, origin);
        });
    accept(stream.request(source, 1, visible, ahead));
    require(blocked.get_future().wait_for(10s) == std::future_status::ready, "worker did not prefetch after collision");
    const auto complete = stream.read();
    require(complete && complete->collision && complete->regions.size() == visible.size() &&
                complete->collision->castRay({2.25, 1, 1}, {2.5, 1, 1}).status ==
                    voxelCollision::CollisionStatus::unavailable,
            "an unrequested region entered collision or delayed publication");
    accept(stream.request(source, 1, visible, reverse));
    require(stream.read() == complete && !stream.request(source, 1, visible, visible),
            "reversing prefetch displaced the visible frame or accepted overlapping requests");
    release.set_value();
    accept(stream.request(source, 1, ahead));
    const auto advanced = voxelControl::readyFrame(stream, source, 1);
    require(cancelled.load() && advanced->metrics.reusedRegionCount == 1 &&
                advanced->collision->castRay({2.25, 1, 1}, {2.5, 1, 1}).status ==
                    voxelCollision::CollisionStatus::clear,
            "late speculative work survived reversal or a valid cached empty region was lost");
#if defined(__APPLE__)
    require(prefetchPriority == QOS_CLASS_BACKGROUND && visiblePriority == QOS_CLASS_UTILITY &&
                collisionPriority == QOS_CLASS_UTILITY,
            std::format("prefetch, visible and collision priorities were {}, {}, {}, expected {}, {}, {}",
                        prefetchPriority.load(), visiblePriority.load(), collisionPriority.load(),
                        static_cast<unsigned>(QOS_CLASS_BACKGROUND), static_cast<unsigned>(QOS_CLASS_UTILITY),
                        static_cast<unsigned>(QOS_CLASS_UTILITY)));
#endif
    auto restored = source;
    ++restored.revision.runIdentity;
    accept(stream.request(restored, 1, ahead));
    const auto replacement = voxelControl::readyFrame(stream, restored, 1);
    require(!stream.request(source, 1, visible) && stream.read() == replacement &&
                !replacement->metrics.reusedRegionCount,
            "a previous run displaced or populated the replacement stream");
    std::printf("[flight-stream] visible %zu bytes | prepared %zu bytes | hits %zu | obsolete prefetch cancelled\n",
                complete->metrics.geometryBytes, advanced->metrics.geometryBytes, advanced->metrics.reusedRegionCount);
}
} // namespace

void checkFlightRegions() {
    checkPriority();
    auto points = voxelControl::slope();
    voxelControl::assignIron(points, 1000);
    const auto matter = voxelControl::commit(points);
    const Source source{{517, matter->fields->revision, simulation::time::deepTimeBoundary(0, 8).value()},
                        matter,
                        voxelControl::ironColumn(matter)};
    checkSpeculation(source);
    checkEviction(source);
}
} // namespace derivean::engine::test
