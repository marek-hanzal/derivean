#include "terrain-stream/CheckSurfaceStream.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <tuple>

namespace derivean::engine::test {
namespace {
using terrainChecks::checked;
using terrainDetail::SurfaceTile;
using terrainStream::SurfaceSet;
constexpr std::array corners{voxelGrid::VoxelIndex{0, 0, 0}, voxelGrid::VoxelIndex{32, 0, 0},
                             voxelGrid::VoxelIndex{64, 0, 0}};

terrainDetail::Coverage coverage(double position, std::uint64_t revision, double temperatureKelvin = 1000) {
    voxelControl::ControlPoints points;
    terrainChecks::addBox(points, {position, 1, 1}, {position + 1, 2, 2});
    terrainChecks::addBox(points, {9, 1, 1}, {10, 2, 2});
    return checked(terrainDetail::buildCoverage(terrainChecks::makeSource(points, revision, temperatureKelvin)));
}

void sameTile(const SurfaceTile& retained, const SurfaceTile& fresh) {
    const auto cell = [](const auto& value) {
        return std::tie(value.offsetX, value.offsetY, value.offsetZ, value.exposedFaces, value.firstExposure,
                        value.exposureCount);
    };
    const auto exposure = [](const auto& value) {
        return std::tie(value.point, value.areaSquareMeters);
    };
    require(
        retained.source == fresh.source && retained.box == fresh.box && retained.faceCount == fresh.faceCount &&
            std::ranges::equal(retained.geometry->cells, fresh.geometry->cells, std::ranges::equal_to{}, cell, cell) &&
            std::ranges::equal(retained.geometry->exposures, fresh.geometry->exposures, std::ranges::equal_to{},
                               exposure, exposure),
        "rebound surface mask, area or material index diverged from a cold tile");
}

void checkCaps() {
    SurfaceSet set;
    auto first = std::make_shared<SurfaceTile>();
    first->storageBytes = terrainStream::maximumSurfaceBytes;
    first->faceCount = terrainStream::maximumSurfaceFaces;
    require(terrainStream::addSurface(set, first), "valid surface budget boundary rejected");
    auto excess = std::make_shared<SurfaceTile>();
    excess->storageBytes = 1;
    require(!terrainStream::addSurface(set, excess) && set.budgetExceeded && set.tiles.size() == 1,
            "oversized surface product displaced an admitted one");
    excess->storageBytes = 0;
    excess->faceCount = 1;
    require(!terrainStream::addSurface(set, excess) && set.tiles.size() == 1, "face budget exceeded");
    set.reusedCount = 1;
    require(!terrainStream::addSurface(set, excess, 1) && set.tiles.front() == first,
            "a distant tile displaced a nearer cache hit");
    require(terrainStream::addSurface(set, excess, 0) && set.tiles.size() == 1 && set.tiles.front() == excess &&
                set.reusedCount == 0 && set.faceCount == 1 && set.storageBytes == 0,
            "a distant cache hit starved closer incoming detail at the face limit");
}
} // namespace

void checkSurfaceStream() {
    checkCaps();
    auto current = coverage(1, 1);
    SurfaceSet initial;
    for (const auto corner : corners) {
        auto tile = std::make_shared<const SurfaceTile>(checked(terrainDetail::buildSurfaceTile(current, corner)));
        require(terrainStream::addSurface(initial, tile), "control tile did not fit");
    }
    const auto previous = terrainStream::sortedSurface(std::move(initial));
    for (const auto& tile : previous->tiles) {
        require(terrainStream::reuseSurface(*previous, tile->box.lower, current.source) == tile,
                "stationary source failed to retain identical surface handles");
    }
    const auto moved = coverage(5, 2);
    require(!terrainStream::reuseSurface(*previous, corners[0], moved.source) &&
                !terrainStream::reuseSurface(*previous, corners[1], moved.source),
            "cached moving faces survived at the departure or arrival");
    const auto unchanged = terrainStream::reuseSurface(*previous, corners[2], moved.source);
    require(unchanged && unchanged->source.material == moved.source.material,
            "a remote change displaced the stable tile or retained its previous material");
    sameTile(*unchanged, checked(terrainDetail::buildSurfaceTile(moved, corners[2])));
    const auto hot = coverage(1, 3, 2400);
    const auto warmed = terrainStream::reuseSurface(*previous, corners[0], hot.source);
    require(warmed && warmed->source.material == hot.source.material,
            "unchanged shape did not rebind the thermal column");
    sameTile(*warmed, checked(terrainDetail::buildSurfaceTile(hot, corners[0])));
    const auto edge = coverage(3, 4);
    require(!terrainStream::reuseSurface(*previous, corners[1], edge.source),
            "closed voxel halo missed an incoming contact");
    auto replaced = current.source;
    ++replaced.revision.runIdentity;
    require(!terrainStream::reuseSurface(*previous, corners[0], replaced), "new run inherited previous tile");
}
} // namespace derivean::engine::test
