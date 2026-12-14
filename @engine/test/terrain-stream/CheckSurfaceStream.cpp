#include "terrain-stream/CheckSurfaceStream.hpp"
#include "terrain-stream/SurfaceTransferCoverage.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include <cstdio>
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
                        value.exposureCount, value.volumePointPlusOne);
    };
    const auto exposure = [](const auto& value) {
        return std::tie(value.point, value.areaSquareMeters);
    };
    require(
        retained.source == fresh.source && retained.box == fresh.box && retained.faceCount == fresh.faceCount &&
            retained.geometry->connectedOffsets == fresh.geometry->connectedOffsets &&
            retained.geometry->connectedPoints == fresh.geometry->connectedPoints &&
            std::ranges::equal(retained.geometry->cells, fresh.geometry->cells, std::ranges::equal_to{}, cell, cell) &&
            std::ranges::equal(retained.geometry->exposures, fresh.geometry->exposures, std::ranges::equal_to{},
                               exposure, exposure),
        "rebound surface mask, area or material index diverged from a cold tile");
}

std::size_t checkReordered(const SurfaceTile& original, const SurfaceTile& reordered) {
    const auto& before = *original.geometry;
    const auto& after = *reordered.geometry;
    require(reordered.faceCount == original.faceCount && !before.exposures.empty() &&
                before.exposures.size() == after.exposures.size() && before.cells.size() == after.cells.size(),
            "reordering the bodies changed the control geometry");
    const auto sameVolume = [&](std::size_t prior, std::size_t current) {
        return prior != current && original.source.matter->fields->extents.at(prior).cornersMeters ==
                                       reordered.source.matter->fields->extents.at(current).cornersMeters;
    };
    for (std::size_t index = 0; index < before.exposures.size(); ++index) {
        require(sameVolume(before.exposures[index].point, after.exposures[index].point),
                "the rebuilt tile selected the wrong exposure after reordering");
    }
    std::size_t known = 0, connected = 0;
    for (std::size_t index = 0; index < before.cells.size(); ++index) {
        const auto prior = before.cells[index].volumePointPlusOne;
        const auto current = after.cells[index].volumePointPlusOne;
        if (prior >= terrainDetail::surfacePointListBit) {
            // Moving the remote body to the front shifts every local ordinal equally.
            // List addresses may remain identical even though all their owners changed.
            const auto priorPoints = terrainDetail::surfaceVolumePoints(before, before.cells[index]);
            const auto currentPoints = terrainDetail::surfaceVolumePoints(after, after.cells[index]);
            require(priorPoints.size() > 1 && std::ranges::equal(priorPoints, currentPoints, sameVolume),
                    "the rebuilt tile lost a connected volume or retained a stale ordinal");
            ++connected;
        } else if (prior == 0) {
            require(current == 0, "an ambiguous cell gained a volume owner after reordering");
        } else {
            require(current && current < terrainDetail::surfacePointListBit && sameVolume(prior - 1, current - 1),
                    "the rebuilt tile retained the old volume owner after reordering");
            ++known;
        }
    }
    require(known > 0, "the owner control had no uniquely occupied cell");
    return connected;
}

void checkRemoteMotion() {
    const auto initial = surfaceTransferCoverage(100, 1);
    const auto moved = surfaceTransferCoverage(101, 2);
    const auto local = surfaceTransferCoverage(1, 3);
    const auto widespread = surfaceTransferCoverage(100, 4, 1.);
    const auto reordered = surfaceTransferCoverage(100, 5, 2, 1800, true);
    SurfaceSet previous, current;
    std::size_t shared = 0, localHits = 0, connected = 0;
    for (std::int64_t column = 0; column < 8; ++column) {
        const voxelGrid::VoxelIndex lower{column * 32, 0, 0};
        const auto tile = std::make_shared<const SurfaceTile>(checked(terrainDetail::buildSurfaceTile(initial, lower)));
        require(terrainStream::addSurface(previous, tile), "reference plane did not fit");
        const auto rebound = terrainStream::reuseSurface(previous, lower, moved.source);
        require(rebound && rebound->source == moved.source && terrainStream::addSurface(current, rebound),
                "remote motion displaced stable surface support");
        sameTile(*rebound, checked(terrainDetail::buildSurfaceTile(moved, lower)));
        shared += tile->geometry == rebound->geometry;
        require(terrainStream::reuseSurface(previous, lower, initial.source) == tile,
                "the stationary request lost its wrapper");
        const auto exposed = terrainStream::reuseSurface(previous, lower, local.source);
        if (column == 0) {
            require(!exposed, "the arriving volume did not invalidate its occupied tile");
        } else {
            require(exposed && exposed->geometry == tile->geometry, "local movement rebuilt a disjoint surface");
            ++localHits;
        }
        require(!terrainStream::reuseSurface(previous, lower, widespread.source),
                "moving the complete plane retained a stale wall");
        require(!terrainStream::reuseSurface(previous, lower, reordered.source),
                "equal geometry and temperature hid a change in source ordinals");
        connected += checkReordered(*tile, checked(terrainDetail::buildSurfaceTile(reordered, lower)));
    }
    require(connected > 0, "the owner control did not exercise a connected volume list");
    std::printf("[flight-stream] reordered %zu cells with multiple connected owners\n", connected);
    std::printf("[flight-stream] remote 1 m motion | %zu faces | %zu of 8 shared tile payloads\n", current.faceCount,
                shared);
    std::printf("[flight-stream] shared tile payloads | stationary 8 | local %zu | widespread 0\n", localHits);
    require(current.faceCount == 8192 && shared == 8, "one remote movement copied the unchanged surface vectors");
    const std::array sets{&previous, &current, &current};
    const auto uniqueBytes = terrainStream::uniqueSurfaceBytes(sets);
    require(uniqueBytes == previous.storageBytes + current.tiles.size() * sizeof(SurfaceTile),
            "concurrent publications double-counted shared geometry or dropped a source wrapper");
    std::printf("[flight-stream] two revisions | %zu unique tile bytes instead of %zu independent bytes\n", uniqueBytes,
                current.storageBytes + previous.storageBytes);
}

void checkCaps() {
    SurfaceSet set;
    auto geometry = std::make_shared<terrainDetail::SurfaceGeometry>();
    geometry->cells.resize(1);
    geometry->exposures.resize(1);
    auto first = std::make_shared<SurfaceTile>();
    first->box = {{0, 0, 0}, {32, 32, 32}};
    first->geometry = geometry;
    first->storageBytes = terrainStream::maximumSurfaceBytes;
    first->faceCount = terrainStream::maximumSurfaceFaces;
    require(terrainStream::addSurface(set, first), "valid surface budget boundary rejected");
    auto excess = std::make_shared<SurfaceTile>();
    excess->box = {{32, 0, 0}, {64, 32, 32}};
    excess->geometry = geometry;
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
    checkRemoteMotion();
    checkCaps();
    auto current = coverage(1, 1);
    SurfaceSet initial;
    for (const auto corner : corners) {
        auto tile = std::make_shared<const SurfaceTile>(checked(terrainDetail::buildSurfaceTile(current, corner)));
        require(terrainStream::addSurface(initial, tile), "control tile did not fit");
    }
    const auto previous = terrainStream::sortedSurface(initial);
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
    require(warmed && warmed->source.material == hot.source.material &&
                warmed->geometry == previous->tiles.front()->geometry,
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
