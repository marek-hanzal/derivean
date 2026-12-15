#include "CheckSurfaceAdmission.hpp"
#include "CheckPageCapacity.hpp"
#include "CheckTileOcclusion.hpp"
#include "TerrainControls.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainStream::TerrainFrame;
using terrainStream::TerrainStream;

void verifyAdmission(const TerrainFrame& frame) {
    const auto& set = *frame.surface;
    auto selection = checked(terrainDetail::selectDetail(*frame.coverage, frame.view));
    std::ranges::sort(selection.surfaceTiles);
    require(!selection.surfaceTileBudgetExceeded && !set.budgetExceeded && set.pages.empty() &&
                set.requestedCount == selection.surfaceTiles.size() &&
                std::ranges::equal(selection.surfaceTiles, set.tiles, {}, std::identity{},
                                   [](const auto& tile) {
                                       return tile->box.lower;
                                   }),
            "admission lost requested terrain or retained stale tiles");
    require(set.tiles.size() <= terrainStream::maximumSurfaceTiles &&
                set.storageBytes <= terrainStream::maximumSurfaceBytes &&
                set.faceCount <= terrainStream::maximumSurfaceFaces &&
                set.faceBytes <= terrainStream::maximumSurfaceFaceBytes &&
                set.faceBytes + set.atlasBytes <= terrainStream::maximumSurfacePageBytes,
            "published surface exceeded its budget");
}
} // namespace

void checkSurfaceAdmission(const TerrainStream::Snapshot& snapshot, const camera::FlightView& view,
                           std::optional<voxelGrid::VoxelIndex> target) {
    TerrainStream stream;
    constexpr std::array offsets{0., 0.03125, 0.0625, 0.125};
    constexpr std::array<std::size_t, 13> visits{0, 1, 2, 3, 2, 1, 0, 1, 2, 3, 2, 1, 0};
    std::array<std::array<std::size_t, 4>, offsets.size()> charges{};
    std::size_t visible = 0, peak = 0, peakPages = 0;
    for (const auto index : visits) {
        auto shifted = view;
        shifted.eyeMeters = world::addVectors(view.eyeMeters, world::scaleVector(view.right, offsets[index]));
        planetChecks::accept(stream.request(snapshot, shifted));
        terrainStream::TerrainStatus status;
        waitUntil("full surface admission timeout", [&] {
            status = stream.read();
            return !status.pending;
        });
        require(status.error.empty(), status.error);
        const auto& frame = status.frame;
        require(frame && frame->snapshot == snapshot && frame->view == shifted && frame->surface && frame->coverage,
                "missing settled flight coverage");
        verifyAdmission(*frame);
        const auto& set = *frame->surface;
        if (!peak) {
            std::printf("admission %ux%u | %zu/%zu tiles | %zu faces | %zu bytes | %zu page bytes\n",
                        view.viewport.widthPixels, view.viewport.heightPixels, set.tiles.size(), set.requestedCount,
                        set.faceCount, set.storageBytes, set.faceBytes + set.atlasBytes);
            checkPageCapacity(set);
        }
        if (!target) {
            return;
        }
        peak = std::max(peak, set.storageBytes);
        peakPages = std::max(peakPages, set.faceBytes + set.atlasBytes);
        const std::array sample{set.tiles.size(), set.storageBytes, set.faceBytes, set.atlasBytes};
        require(!charges[index][0] || charges[index] == sample, "arrival direction changed page charges");
        charges[index] = sample;
        if (index == 0) {
            const auto tile = terrainStream::reuseSurface(set, *target, frame->coverage->source);
            require(tile != nullptr, "missing the visible tile after reversing the flight");
            const auto count = checkTileOcclusion(*frame, *tile);
            require(count && (!visible || count == visible), "resolved tile lost visible pixels after returning");
            visible = count;
        }
    }
    std::printf("two round trips | %zu poses | %zu visible pixels | peak %zu tile bytes, %zu page bytes\n",
                visits.size(), visible, peak, peakPages);
}
} // namespace derivean::engine::test::terrainChecks
