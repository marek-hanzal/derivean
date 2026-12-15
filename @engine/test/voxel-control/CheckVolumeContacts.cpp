#include "CheckVoxelControls.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "voxel-grid/fn/ConnectedVolumePoints.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <array>
#include <format>

namespace derivean::engine::test::voxelControl {
namespace {
using namespace voxelGrid;
using terrainChecks::addBox;
using terrainChecks::checked;
using terrainChecks::makeSource;

const Voxel& occupied(const Geometry& geometry, VoxelIndex index) {
    const auto* voxel = findVoxel(geometry, index);
    require(voxel && voxel->exposedFaces, "expected an occupied boundary cell");
    return *voxel;
}

void checkCroppedContact(VolumeContactScratch& scratch, double limit, bool oblique) {
    // Each tetrahedron fills part of the target cell and the pair shares a full triangle.
    // The common plane Y = 1/16 m has material contact only where X (or X+Z) <= limit.
    // The oblique triangle's bounds always overlap the voxel even when its area does not.
    ControlPoints points;
    for (double tipY : {-0.0625, 0.1875}) {
        using world::Vector3Double;
        const Vector3Double first{-4, 0.0625, oblique ? -4. : 0.0625};
        const Vector3Double second{oblique ? 2. : limit, 0.0625, oblique ? limit - 2 : -4.};
        const Vector3Double third{oblique ? limit - 2 : limit, 0.0625, oblique ? 2. : 4.};
        const Vector3Double tip{1, tipY, oblique ? 1. : 0.0625};
        points.push_back(uniformMatter({{first, second, third, tip}}, 0));
    }
    const auto source = makeSource(std::move(points), 1);
    const auto geometry = checked(buildGeometry(source.matter, {{-2, -1, -1}, {2, 2, 2}}));
    const auto& voxel = occupied(*geometry, {0, 0, 0});
    const auto parts = volumeContributions(*geometry, voxel);
    require(parts.size() == 2 && parts[0].occupiedCubicMeters > 0 && parts[1].occupiedCubicMeters > 0,
            "both solids must enter this cell");
    const auto members = checked(connectedVolumePoints(*geometry, voxel, scratch));
    const bool joined = std::ranges::equal(members, std::array{0, 1});
    require(limit > 0 ? joined : members.empty(),
            std::format("contact plane {} <= {} m returned {} sources, expected {}", oblique ? "X+Z" : "X", limit,
                        members.size(), limit > 0 ? 2 : 0));
}

void checkChain(VolumeContactScratch& scratch) {
    ControlPoints points;
    addBox(points, {-1, 1.953125, 6370999}, {1, 2.125, 6371002});
    const auto source = makeSource(std::move(points), 1);
    const auto geometry = checked(buildGeometry(source.matter, {{0, 16, 50968008}, {1, 17, 50968009}}));
    const auto& voxel = occupied(*geometry, geometry->box.lower);
    const auto members = checked(connectedVolumePoints(*geometry, voxel, scratch));
    require(std::ranges::equal(members, std::array{3, 4, 5}), "lost the local 3-5-4 face chain in one slab");

    ControlPoints detached;
    addBox(detached, {-1, 0, 6370999}, {0.1015625, 1.828125, 6371002});
    addBox(detached, {0.109375, 0, 6370999}, {1, 1.828125, 6371002});
    const auto split = makeSource(std::move(detached), 1);
    const auto disconnected = checked(buildGeometry(split.matter, {{0, 14, 50968008}, {1, 15, 50968009}}));
    const auto& mixed = occupied(*disconnected, disconnected->box.lower);
    require(mixed.volumeContributionCount == 3 && checked(connectedVolumePoints(*disconnected, mixed, scratch)).empty(),
            "joined the disconnected third piece across the air gap");
}

void checkSinglePoint() {
    ControlPoints points;
    addBox(points, {-1, 0, 6370999}, {1, 1.828125, 6371002});
    const auto source = makeSource(std::move(points), 1);
    const auto geometry = checked(buildGeometry(source.matter, {{0, 14, 50968008}, {1, 15, 50968009}}));
    const auto& voxel = occupied(*geometry, geometry->box.lower);
    VolumeContactScratch scratch{};
    require(std::ranges::equal(checked(connectedVolumePoints(*geometry, voxel, scratch)), std::array{3}) &&
                !scratch.region && scratch.points.capacity() == 0 && scratch.parents.capacity() == 0,
            "single-point proof allocated a contact graph or returned a wrong source");
    auto invalid = voxel;
    ++invalid.volumeContributionCount;
    require(!connectedVolumePoints(*geometry, invalid, scratch), "accepted an invalid volume span");
    Geometry corrupt = *geometry;
    corrupt.volumeContributions.front().point = terrainDetail::maximumSourcePoints;
    require(!connectedVolumePoints(corrupt, voxel, scratch), "accepted an out-of-budget S01 point");
    corrupt.volumeContributions.front().point = 3;
    corrupt.volumeContributions.front().occupiedCubicMeters = 0;
    require(checked(connectedVolumePoints(corrupt, voxel, scratch)).empty(), "a zero contribution identified a source");
    corrupt.volumeContributions.front().occupiedCubicMeters = -1;
    require(!connectedVolumePoints(corrupt, voxel, scratch), "accepted a negative volume");
}
} // namespace

void checkVolumeContacts() {
    checkSinglePoint();
    VolumeContactScratch scratch{};
    for (bool oblique : {false, true}) {
        for (double limit : {-0.125, -0.015625, 0., 0.015625, 0.0625}) {
            checkCroppedContact(scratch, limit, oblique);
        }
    }
    checkChain(scratch);
}
} // namespace derivean::engine::test::voxelControl
