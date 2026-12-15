#include "CheckSurfacePage.hpp"
#include "TerrainControls.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainStream::addSurface;
using terrainStream::SurfaceSet;

// Synthetic charges exercise exact resource boundaries without allocating the limit.
SurfaceSet::Tile charge(std::int64_t column, std::size_t storage, std::size_t faces, std::size_t slots = 1,
                        std::size_t extraChannels = 0) {
    auto tile = std::make_shared<terrainDetail::SurfaceTile>();
    tile->box = {{column, 0, 0}, {column + 32, 32, 32}};
    auto geometry = std::make_shared<terrainDetail::SurfaceGeometry>();
    geometry->cells.resize(slots);
    geometry->connectedPoints.resize(extraChannels);
    geometry->exposures.resize(slots);
    tile->geometry = std::move(geometry);
    tile->faceCount = faces;
    tile->storageBytes = storage;
    return tile;
}

void sameContents(const SurfaceSet& before, const SurfaceSet& after) {
    require(before.tiles == after.tiles && before.pages == after.pages && before.reusedCount == after.reusedCount &&
                before.storageBytes == after.storageBytes && before.faceCount == after.faceCount &&
                before.faceBytes == after.faceBytes && before.atlasBytes == after.atlasBytes && after.budgetExceeded,
            "rejected addition changed previous contents");
}

void checkPublication() {
    SurfaceSet set;
    set.requestedCount = 3;
    require(addSurface(set, charge(0, 300, 6)) && addSurface(set, charge(-32, 400, 6)), "failed to reserve two pages");
    set.reusedCount = 1;
    const auto snapshot = terrainStream::sortedSurface(set);
    require(snapshot->pages.empty() && set.pages.size() == 2 && snapshot->tiles.front() == set.tiles.back() &&
                snapshot->tiles.back() == set.tiles.front() && snapshot->storageBytes == 700 &&
                snapshot->faceCount == 12 && snapshot->atlasBytes == 8192 && snapshot->faceBytes == 48 &&
                snapshot->requestedCount == 3 && snapshot->reusedCount == 1 && !snapshot->budgetExceeded,
            "publication lost totals or leaked the working index");
    require(addSurface(set, charge(-64, 500, 6)) && set.pages.size() == 2 && set.tiles.size() == 3 &&
                snapshot->tiles.size() == 2 && snapshot->storageBytes == 700 && set.storageBytes == 1200 &&
                set.atlasBytes == snapshot->atlasBytes && set.faceBytes == 72,
            "adding a neighbour broke the immutable publication or copied the worker index");
}

void checkRollback() {
    SurfaceSet set;
    constexpr auto third = terrainStream::maximumSurfaceBytes / 3;
    for (const auto lower : {0, 32, 64}) {
        require(addSurface(set, charge(lower, third, 6)), "failed to occupy a third of the CPU budget");
    }
    set.reusedCount = 3;
    const auto before = set;
    require(!addSurface(set, charge(96, 2 * third + 1, 6), 1), "incoming tile evicted a higher priority hit");
    sameContents(before, set);
    const auto incoming = charge(96, 2 * third, 6);
    require(addSurface(set, incoming, 1) && set.reusedCount == 1 && set.tiles.size() == 2 &&
                set.tiles.front() == before.tiles.front() && set.tiles.back() == incoming && set.pages.size() == 2 &&
                set.storageBytes == terrainStream::maximumSurfaceBytes && set.faceBytes == 48 &&
                set.atlasBytes == 2 * 4096,
            "two-page replacement lost priority or charged stale storage");
}

void checkRepricing() {
    SurfaceSet set;
    constexpr auto limit = terrainStream::maximumSurfaceFaces;
    require(addSurface(set, charge(64, 1, limit - 2049)) && addSurface(set, charge(0, 1, 2048, 2048)),
            "valid compact face charges rejected");
    const auto before = set;
    require(!addSurface(set, charge(32, 1, 1)), "widening earlier faces escaped the instance limit");
    sameContents(before, set);
    SurfaceSet mixed;
    require(addSurface(mixed, charge(0, 1, 2048, 2048)) && addSurface(mixed, charge(32, 1, 1)) &&
                mixed.faceBytes == 2049 * 16 && mixed.atlasBytes == 81920,
            "the last owner did not widen all earlier faces");
    mixed.reusedCount = 2;
    require(addSurface(mixed, charge(64, terrainStream::maximumSurfaceBytes - 1, 1), 1) &&
                mixed.faceBytes == 2049 * 4 && mixed.atlasBytes == 73728 + 4096 && mixed.reusedCount == 1,
            "eviction did not restore compact encoding");
}

void checkExceptionCharges() {
    SurfaceSet set;
    require(addSurface(set, charge(0, 1000, 113, 113, 7)) && set.atlasBytes == 4096,
            "1024 channels did not fit the narrow row");
    require(addSurface(set, charge(32, 500, 1)) && set.atlasBytes == 8192 && addSurface(set, charge(64, 500, 1)) &&
                set.atlasBytes == 12288,
            "adding a neighbour failed to widen the shared atlas");
    set.reusedCount = 3;
    require(addSurface(set, charge(96, terrainStream::maximumSurfaceBytes - 1000, 1), 1) && set.reusedCount == 1 &&
                set.atlasBytes == 8192,
            "eviction retained an obsolete wide row");

    SurfaceSet tall;
    constexpr auto channels = 2048U * 2048U;
    require(addSurface(tall, charge(0, 2 * channels, 512, 512, channels - 512 * 9)) && tall.atlasBytes == 4 * channels,
            "maximum atlas height failed admission");
    const auto before = tall;
    require(!addSurface(tall, charge(32, 500, 1)), "oversized texture passed the device height limit");
    sameContents(before, tall);
}

void checkSparsePages() {
    SurfaceSet sparse;
    constexpr auto pages = terrainStream::maximumSurfacePageBytes / (8192 + 4 * 114);
    for (std::size_t page = 0; page < pages; ++page) {
        require(addSurface(sparse, charge(static_cast<std::int64_t>(page) * 64, 256, 114, 114)),
                "sparse atlas stopped below its permitted size");
    }
    require(!addSurface(sparse, charge(pages * 64, 256, 114, 114)) && sparse.tiles.size() == pages &&
                sparse.faceBytes == pages * 4 * 114 && sparse.atlasBytes == pages * 8192,
            "sparse atlas exceeded the combined instance and texture budget");
    SurfaceSet empty;
    for (std::size_t index = 0; index < terrainStream::maximumSurfaceTiles; ++index) {
        require(addSurface(empty, charge(static_cast<std::int64_t>(index) * 32, 256, 0, 0)),
                "empty tiles were charged a device allocation");
    }
    require(!addSurface(empty, charge(terrainStream::maximumSurfaceTiles * 32, 256, 0, 0)) && empty.budgetExceeded &&
                empty.faceBytes == 0 && empty.atlasBytes == 0,
            "empty occupancy bypassed the work limit");
}
} // namespace

void checkPageAdmission() {
    checkPublication();
    checkRollback();
    checkRepricing();
    checkExceptionCharges();
    checkSparsePages();
}
} // namespace derivean::engine::test::terrainChecks
