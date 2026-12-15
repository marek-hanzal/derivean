#include "CheckSurfacePage.hpp"
#include "PageAllocationCounter.hpp"
#include "TerrainControls.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <bit>
#include <cmath>

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainDetail::SurfaceTile;

ControlPoints plane(Vector3Double origin, double tilt, double skew, double height, unsigned permutation, bool reverse) {
    const auto position = [&](double column, double row, double depth = 0.) {
        const auto level = height + tilt * (column - 2) + skew * (row - 2) + (reverse ? depth : -depth);
        const std::array values{column, row, level};
        return world::addVectors(origin,
                                 {values[permutation], values[(permutation + 1) % 3], values[(permutation + 2) % 3]});
    };
    const world::MaterialVolume support{{position(-16, -16), position(32, -16), position(-16, 32), position(2, 2, 64)}};
    return {voxelControl::uniformMatter(support, 0)};
}

std::size_t compareNative(const SurfaceTile& tile) {
    require(tile.geometry &&
                tile.storageBytes == sizeof(SurfaceTile) + sizeof(terrainDetail::SurfaceGeometry) +
                                         tile.geometry->cells.capacity() * sizeof(terrainDetail::SurfaceCell) +
                                         tile.geometry->exposures.capacity() * sizeof(voxelGrid::ExposedContribution) +
                                         tile.geometry->connectedPoints.capacity() * sizeof(std::uint16_t) +
                                         tile.geometry->connectedOffsets.capacity() * sizeof(std::uint32_t),
            "missing surface geometry or incorrect allocation accounting");
    PageAllocationCounter counter;
    std::size_t reservedBytes = 0;
    {
        std::pmr::vector<std::uint32_t> words(&counter);
        words.reserve(tile.faceCount);
        checkSurfaceWords(terrainDetail::surfacePageOrigin(tile.box.lower), tile, words);
        reservedBytes = words.capacity() * sizeof(std::uint32_t);
    }
    require(counter.balanced(tile.faceCount ? 1 : 0, reservedBytes), "unexpected wall allocation or lifetime");
    const auto reference = checked(voxelGrid::buildGeometry(tile.source.matter, tile.box));
    std::vector<bool> visited(reference->voxelIndices.size());
    std::size_t faces = 0;
    for (const auto& cell : tile.geometry->cells) {
        const auto lower = tile.box.lower;
        const voxelGrid::VoxelIndex index{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                                          lower.coordinateZ + cell.offsetZ};
        const auto* voxel = voxelGrid::findVoxel(*reference, index);
        const auto slot = voxelGrid::voxelOffset(tile.box, index);
        require(voxel && !visited.at(slot) && voxel->exposedFaces == cell.exposedFaces && cell.exposedFaces,
                std::format("tile ({},{},{}) mask {} versus S09b {}", index.coordinateX, index.coordinateY,
                            index.coordinateZ, cell.exposedFaces, voxel ? voxel->exposedFaces : 0));
        visited[slot] = true;
        const auto volumes = voxelGrid::volumeContributions(*reference, *voxel);
        const auto owner = volumes.size() == 1 ? volumes.front().point + 1 : 0;
        const auto connected = terrainDetail::surfaceVolumePoints(*tile.geometry, cell);
        if (connected.empty()) {
            require(owner == cell.volumePointPlusOne, "tile reported a different occupied source than S09b");
        } else {
            require(connected.size() > 1 && std::ranges::is_sorted(connected) &&
                        std::ranges::is_permutation(connected, volumes, {}, std::identity{},
                                                    &world::VolumeContribution::point),
                    "local exception lost or added physical sources");
        }
        const auto expected = voxelGrid::exposedContributions(*reference, *voxel);
        const auto actual = std::span(tile.geometry->exposures).subspan(cell.firstExposure, cell.exposureCount);
        require(expected.size() == actual.size() && !actual.empty(), "missing material contributions");
        for (std::size_t entry = 0; entry < expected.size(); ++entry) {
            require(expected[entry].point == actual[entry].point && expected[entry].areaSquareMeters > 0,
                    "wall has a different S04 owner");
            compare(actual[entry].areaSquareMeters, tile.singlePlane ? 1 : expected[entry].areaSquareMeters,
                    "exposure weight");
        }
        faces += std::popcount(cell.exposedFaces);
    }
    const auto count = std::ranges::count_if(reference->voxels, [](const auto& voxel) {
        return voxel.exposedFaces != 0;
    });
    require(static_cast<std::size_t>(count) == tile.geometry->cells.size() && faces == tile.faceCount,
            "missing exposed cells");
    return faces;
}

void checkConnectedBox() {
    ControlPoints points;
    addBox(points, {}, {0.125, 0.125, 0.125});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(points, 1)));
    const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, {}));
    const auto& geometry = *tile.geometry;
    require(geometry.cells.size() == 1 && tile.faceCount == 6, "one native voxel must have six walls");
    const auto connected = terrainDetail::surfaceVolumePoints(geometry, geometry.cells.front());
    require(std::ranges::equal(connected, std::array{0, 1, 2, 3, 4, 5}) &&
                terrainDetail::surfaceExtraChannels(geometry) == 7 && geometry.connectedOffsets.size() == 1,
            "six face-connected tetrahedra lost the shared cell witness");
    require(compareNative(tile) == 6, "witness changed the material choice or native geometry");
}

void checkIndirectOwner(bool touching) {
    ControlPoints points;
    // The full supporting voxel has no exterior of its own. Its connected cap
    // lies in a discarded neighbour. Moving both boundaries inside the voxel
    // instead leaves two disconnected occupied intervals and no unique source.
    addBox(points, {-1, 0, -1}, {1, touching ? 2. : 1.953125, 2});
    addBox(points, {-1, touching ? 2. : 1.9609375, -1}, {1, touching ? 2.03125 : 2., 2});
    const auto coverage = checked(terrainDetail::buildCoverage(makeSource(points, 1)));
    const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, {}));
    const auto& geometry = *tile.geometry;
    const auto cell = std::ranges::find_if(geometry.cells, [](const auto& candidate) {
        return candidate.offsetX == 0 && candidate.offsetY == 15 && candidate.offsetZ == 8;
    });
    require(cell != geometry.cells.end(), "missing supported wall");
    const auto exposures = std::span(geometry.exposures).subspan(cell->firstExposure, cell->exposureCount);
    if (touching) {
        require(cell->volumePointPlusOne != 0 && !exposures.empty() &&
                    std::ranges::none_of(exposures,
                                         [&](const auto& part) {
                                             return part.point + 1 == cell->volumePointPlusOne;
                                         }),
                "a neighbouring exposure was mistaken for occupied volume");
    } else {
        require(!cell->volumePointPlusOne && exposures.size() > 1, "mixed wall was assigned a unique volume owner");
    }
}
} // namespace

void checkSurfaceTile() {
    checkSurfacePage();
    checkPageAdmission();
    checkConnectedBox();
    checkIndirectOwner(true);
    checkIndirectOwner(false);
    constexpr std::array origins{Vector3Double{}, Vector3Double{-6371000, 0, 20}, Vector3Double{0, 6371000, -24}};
    std::size_t total = 0;
    for (unsigned index = 0; index < origins.size(); ++index) {
        for (const bool reverse : {false, true}) {
            for (const auto tilt : {0., 0.375, -0.8125, 1.}) {
                const auto skew = tilt == 0 ? 0. : -0.25;
                const auto height = tilt == 0 ? 2.0625 : 2.03125;
                const auto body = plane(origins[index], tilt, skew, height, index, reverse);
                const auto coverage = checked(terrainDetail::buildCoverage(makeSource(body, 1)));
                const auto lower = voxelGrid::voxelIndexAt(origins[index]).value();
                const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, lower));
                require(tile.singlePlane && tile.faceCount > 0, "valid isolated plane missed fast projection");
                total += compareNative(tile);
            }
        }
    }
    for (const auto& shape : {voxelControl::separatedLayers(), voxelControl::textureMixture(), voxelControl::slope()}) {
        const auto coverage = checked(terrainDetail::buildCoverage(makeSource(shape, 1)));
        const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, {}));
        require(!tile.singlePlane && tile.faceCount > 0, "multi-interface tile used single plane");
        total += compareNative(tile);
        require(!terrainDetail::buildSurfaceTile(coverage, {1, 0, 0}), "misaligned tile accepted");
        std::stop_source cancellation;
        cancellation.request_stop();
        require(!terrainDetail::buildSurfaceTile(coverage, {}, cancellation.get_token()), "cancelled tile accepted");
    }
    ControlPoints sheet;
    addBox(sheet, {0, 0, 1}, {1, 1, 1.03125});
    const auto thin = checked(terrainDetail::buildCoverage(makeSource(sheet, 1)));
    const auto projection = checked(terrainDetail::buildSurfaceTile(thin, {}));
    require(thin.triangleCount == 12 && !projection.singlePlane && compareNative(projection) == 0,
            "a detached sheet below majority must persist only in physical coverage");
    std::printf("S10c | 24 single planes and 4 complex tiles matched %zu native faces and S04 exposures\n", total);
}
} // namespace derivean::engine::test::terrainChecks
