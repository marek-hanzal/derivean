#include "terrain-stream/StreamControls.hpp"
#include "terrain-stream/SurfaceTransferCoverage.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include <tuple>

namespace derivean::engine::test {
namespace {
using terrainChecks::checked;
using terrainDetail::SurfaceTile;
using terrainStream::SurfaceSet;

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
    const auto previous = prepareTiles(initial);
    const auto moved = surfaceTransferCoverage(101, 2);
    const auto current = prepareTiles(moved, previous);
    const auto reordered = surfaceTransferCoverage(100, 3, 2, 1800, true);
    const auto widespread = surfaceTransferCoverage(100, 4, 1.);
    const auto local = surfaceTransferCoverage(1, 5);
    std::size_t connected = 0;
    require(current.faceCount == 8192 && current.storageBytes == previous.storageBytes,
            "remote motion changed the resident plane");
    for (std::size_t index = 0; index < previous.tiles.size(); ++index) {
        const auto& tile = previous.tiles[index];
        const auto& rebound = current.tiles.at(index);
        const auto lower = tile->box.lower;
        require(rebound != tile && rebound->geometry == tile->geometry && rebound->source == moved.source,
                "a remote motion copied the plane or retained its old source");
        sameTile(*rebound, checked(terrainDetail::buildSurfaceTile(moved, lower)));
        require(terrainStream::reuseSurface(previous, lower, initial.source) == tile, "stationary wrapper was lost");
        const auto share = terrainStream::reuseSurface(previous, lower, local.source);
        require(index ? share && share->geometry == tile->geometry : !share,
                "arrival must invalidate only the occupied tile");
        require(!terrainStream::reuseSurface(previous, lower, widespread.source) &&
                    !terrainStream::reuseSurface(previous, lower, reordered.source),
                "moving the plane or changing its ordinals retained a stale wall");
        connected += checkReordered(*tile, checked(terrainDetail::buildSurfaceTile(reordered, lower)));
    }
    require(connected > 0, "the owner control did not exercise a connected volume list");

    const auto nearby = prepareTiles(local);
    const auto shifted = surfaceTransferCoverage(5, 6);
    require(!terrainStream::reuseSurface(nearby, {0, 0, 0}, shifted.source) &&
                !terrainStream::reuseSurface(nearby, {32, 0, 0}, shifted.source),
            "cached moving faces survived at the departure or arrival");
    const auto hot = surfaceTransferCoverage(1, 7, 2, 2400);
    const auto warmed = terrainStream::reuseSurface(nearby, {0, 0, 0}, hot.source);
    require(warmed && warmed->source.material == hot.source.material &&
                warmed->geometry == nearby.tiles.front()->geometry,
            "unchanged shape did not rebind the thermal column");
    sameTile(*warmed, checked(terrainDetail::buildSurfaceTile(hot, {0, 0, 0})));
    const auto contact = surfaceTransferCoverage(3, 8);
    require(!terrainStream::reuseSurface(nearby, {32, 0, 0}, contact.source), "closed halo missed an incoming contact");
    auto replaced = local.source;
    ++replaced.revision.runIdentity;
    require(!terrainStream::reuseSurface(nearby, {0, 0, 0}, replaced), "new run inherited previous tile");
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
}
} // namespace derivean::engine::test
