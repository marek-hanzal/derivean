#include "CheckSurfaceAdmission.hpp"
#include "CheckPageCapacity.hpp"
#include "CheckTileOcclusion.hpp"
#include "TerrainControls.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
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
} // namespace

void checkSurfaceAdmission(const TerrainStream::Snapshot& snapshot, const camera::FlightView& view,
                           std::optional<voxelGrid::VoxelIndex> target) {
    TerrainStream stream;
    const auto frame = settled(stream, snapshot, view);
    const auto& set = *frame->surface;
    const auto selection = checked(terrainDetail::selectDetail(*frame->coverage, view));
    require(!selection.surfaceTileBudgetExceeded && set.requestedCount == selection.surfaceTiles.size(),
            "worker and request selection differ");
    require(set.tiles.size() <= terrainStream::maximumSurfaceTiles &&
                set.storageBytes <= terrainStream::maximumSurfaceBytes &&
                set.faceCount <= terrainStream::maximumSurfaceFaces,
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
        std::printf("inclined target rank %zu admitted %d\n", rank, retained(*frame, *target));
    }
    for (const auto lower : missing) {
        if (retained(*frame, lower)) {
            continue;
        }
        if (target && lower != missing.front() && lower != *target) {
            continue;
        }
        const auto candidate = checked(terrainDetail::buildSurfaceTile(*frame->coverage, lower));
        if (lower == missing.front()) {
            require(set.tiles.size() == terrainStream::maximumSurfaceTiles ||
                        set.storageBytes + candidate.storageBytes > terrainStream::maximumSurfaceBytes ||
                        set.faceCount + candidate.faceCount > terrainStream::maximumSurfaceFaces,
                    "first omission does not correspond to a real cap");
        }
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
            return;
        }
    }
}
} // namespace derivean::engine::test::terrainChecks
