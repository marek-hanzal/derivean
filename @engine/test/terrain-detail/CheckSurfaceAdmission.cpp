#include "CheckSurfaceAdmission.hpp"
#include "CheckPageCapacity.hpp"
#include "CheckTileOcclusion.hpp"
#include "TerrainControls.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ranges>
#include <thread>

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainStream::TerrainFrame;
using terrainStream::TerrainStream;
using namespace std::chrono_literals;

std::shared_ptr<const TerrainFrame> settled(TerrainStream& stream, const TerrainStream::Snapshot& snapshot,
                                            const camera::FlightView& view) {
    planetChecks::accept(stream.request(snapshot, view));
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    for (;;) {
        auto status = stream.read();
        require(status.error.empty(), status.error);
        if (!status.pending) {
            require(status.frame && status.frame->snapshot == snapshot && status.frame->view == view &&
                        status.frame->surface && status.frame->coverage,
                    "missing settled flight coverage");
            return status.frame;
        }
        require(std::chrono::steady_clock::now() < deadline, "timed out waiting for actual tile admission");
        std::this_thread::sleep_for(1ms);
    }
}

bool retained(const TerrainFrame& frame, voxelGrid::VoxelIndex lower) {
    return std::ranges::binary_search(frame.surface->tiles, lower, {}, [](const auto& tile) {
        return tile->box.lower;
    });
}

void checkReversal(TerrainStream& stream, const TerrainStream::Snapshot& snapshot, const camera::FlightView& view,
                   voxelGrid::VoxelIndex target) {
    constexpr std::array offsets{0., 0.03125, 0.0625, 0.125};
    constexpr std::array<std::size_t, 13> visits{0, 1, 2, 3, 2, 1, 0, 1, 2, 3, 2, 1, 0};
    std::array<std::array<std::size_t, 4>, offsets.size()> charges{};
    std::size_t visible = 0, peak = 0, peakPages = 0;
    for (const auto index : visits) {
        auto shifted = view;
        shifted.eyeMeters = world::addVectors(view.eyeMeters, world::scaleVector(view.right, offsets[index]));
        const auto frame = settled(stream, snapshot, shifted);
        const auto& set = *frame->surface;
        auto requested = checked(terrainDetail::selectDetail(*frame->coverage, shifted)).surfaceTiles;
        std::ranges::sort(requested);
        require(!set.budgetExceeded && set.requestedCount == requested.size() && set.pages.empty() &&
                    std::ranges::equal(requested, set.tiles, {}, std::identity{},
                                       [](const auto& tile) {
                                           return tile->box.lower;
                                       }),
                "reversal lost requested terrain or retained a stale tile");
        const auto total = set.faceBytes + set.atlasBytes;
        require(set.storageBytes <= terrainStream::maximumSurfaceBytes &&
                    set.faceBytes <= terrainStream::maximumSurfaceFaceBytes &&
                    total <= terrainStream::maximumSurfacePageBytes,
                "reversal exceeded the published terrain budget");
        peak = std::max(peak, set.storageBytes);
        peakPages = std::max(peakPages, total);
        const std::array sample{set.tiles.size(), set.storageBytes, set.faceBytes, set.atlasBytes};
        if (charges[index][0]) {
            require(charges[index] == sample, "arrival direction changed page charges");
        }
        charges[index] = sample;
        if (index == 0) {
            const auto tile = terrainStream::reuseSurface(set, target, frame->coverage->source);
            require(tile != nullptr, "missing the visible tile after reversing the flight");
            const auto count = checkTileOcclusion(*frame, *tile);
            require(count && (!visible || count == visible), "resolved tile lost visible pixels after returning");
            visible = count;
        }
    }
    std::printf("two round trips | %zu poses | %zu visible pixels | peak %zu tile bytes, %zu page bytes\n",
                visits.size(), visible, peak, peakPages);
}
} // namespace

void checkObliqueAdmission(const TerrainStream::Snapshot& snapshot, const camera::FlightView& view, double pitch) {
    // Measured missing tiles at the left, right and upper frustum edges. At 56 m
    // use the first omitted fullscreen tile with a resolvable camera-facing edge.
    using voxelGrid::VoxelIndex;
    const bool panel = view.viewport.heightPixels == 2234;
    const auto steep =
        panel ? VoxelIndex{-37928960, -14210272, -28868864} : VoxelIndex{-37930880, -14208128, -28867552};
    const auto shallow =
        panel ? VoxelIndex{-37931072, -14210752, -28865888} : VoxelIndex{-37931200, -14210624, -28865792};
    checkSurfaceAdmission(snapshot, view, pitch < -1. ? steep : shallow);
}

void checkSurfaceAdmission(const TerrainStream::Snapshot& snapshot, const camera::FlightView& view,
                           std::optional<voxelGrid::VoxelIndex> target) {
    TerrainStream stream;
    auto frame = settled(stream, snapshot, view);
    const auto& set = *frame->surface;
    const auto selection = checked(terrainDetail::selectDetail(*frame->coverage, view));
    require(!selection.surfaceTileBudgetExceeded && set.requestedCount == selection.surfaceTiles.size(),
            "worker and request selection differ");
    require(set.tiles.size() <= terrainStream::maximumSurfaceTiles &&
                set.storageBytes <= terrainStream::maximumSurfaceBytes &&
                set.faceCount <= terrainStream::maximumSurfaceFaces &&
                set.faceBytes <= terrainStream::maximumSurfaceFaceBytes &&
                set.faceBytes + set.atlasBytes <= terrainStream::maximumSurfacePageBytes,
            "published surface exceeded the physical limits");
    const auto found = std::ranges::find_if(selection.surfaceTiles, [&](auto lower) {
        return !retained(*frame, lower);
    });
    const auto missing =
        std::span(selection.surfaceTiles).subspan(static_cast<std::size_t>(found - selection.surfaceTiles.begin()));
    std::printf("admission %ux%u | %zu/%zu tiles | %zu faces | %zu bytes | limited %d\n", view.viewport.widthPixels,
                view.viewport.heightPixels, set.tiles.size(), set.requestedCount, set.faceCount, set.storageBytes,
                set.budgetExceeded);
    require(missing.empty() != set.budgetExceeded, "missing tiles must be reported by the worker");
    checkPageCapacity(*frame, selection);
    if (target) {
        const auto selected = std::ranges::find(selection.surfaceTiles, *target);
        require(selected != selection.surfaceTiles.end(), "visible inclined target was not requested");
        const auto rank = static_cast<std::size_t>(selected - selection.surfaceTiles.begin()) + 1;
        std::printf("visible target rank %zu admitted %d\n", rank, retained(*frame, *target));
    }
    for (const auto lower : missing) {
        if (retained(*frame, lower)) {
            continue;
        }
        if (target && lower != missing.front() && lower != *target) {
            continue;
        }
        const auto candidate = checked(terrainDetail::buildSurfaceTile(*frame->coverage, lower));
        if (target && lower != *target) {
            continue;
        }
        // Preserve the published set for the seven poses used by the independent Metal
        // comparison. Only the eye changes while a newly selected view would be in flight.
        auto shifted = *frame;
        std::array<std::size_t, 7> counts{};
        constexpr std::array offsets{0., 0.03125, 0.0625, 0.125, 0.0625, 0.03125, 0.};
        for (std::size_t index = 0; index < offsets.size(); ++index) {
            shifted.view.eyeMeters = world::addVectors(view.eyeMeters, world::scaleVector(view.right, offsets[index]));
            std::printf("offset %.5f m | ", offsets[index]);
            counts[index] = checkTileOcclusion(shifted, candidate);
        }
        require(std::ranges::equal(counts, counts | std::views::reverse),
                "reversed eye path changed visible tile coverage");
        if (std::ranges::max(counts) != 0) {
            break;
        }
    }
    require(missing.empty(), "resolved admission control lost a requested tile");
    if (target) {
        frame.reset();
        checkReversal(stream, snapshot, view, *target);
    }
}
} // namespace derivean::engine::test::terrainChecks
