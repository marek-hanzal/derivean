#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceVoxel.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/SampleMaterial.hpp"

namespace derivean::engine::surfaceExplorer {

inline bool verifyFootVoxelReanchor(double radius, double gravity) {
    const std::array radii{0.5 * radius, radius, radius + 100.};
    const auto grid = world::buildWorldGrid(4, radii, radius);
    SurfacePlayerCollision collision;
    SurfaceExplorer explorer;
    explorer.chartMeters = {reanchorDistanceMeters + 0.03125, 30.875};
    const auto cube = captureFootVoxel(explorer, *grid, 0.);
    const auto before = world::intersectCube(*grid, {}, cube);
    advanceSurfaceExplorer(collision, explorer, {}, radius, gravity, 100000., 0.);
    const auto moved = captureFootVoxel(explorer, *grid, 0.);
    const auto after = world::intersectCube(*grid, {}, moved);
    if (!before || !after || explorer.surfaceGridOriginCells.x == 0 || before->parts.size() != 2 ||
        before->parts.size() != after->parts.size() ||
        world::computeVectorLength(world::subtractVectors(cube.centerMeters, moved.centerMeters)) > 4.e-9) {
        return false;
    }
    for (unsigned index = 0; index < 3; ++index) {
        if (world::computeVectorLength(world::subtractVectors(cube.axes[index], moved.axes[index])) > 1.e-12) {
            return false;
        }
    }
    for (unsigned index = 0; index < before->parts.size(); ++index) {
        const auto& original = before->parts[index];
        const auto& current = after->parts[index];
        if (original.address != current.address ||
            std::abs(original.volumeCubicMeters - current.volumeCubicMeters) > 1.e-10) {
            return false;
        }
    }
    // One rotating frame spans the surface. Moving the player's chart must
    // preserve that owner on both sides of the radial cut.
    auto inventory =
        world::makeInventory(grid, {{{"silicate", 1}, "solid"}}, {{{{"oxygen", 1.}}}}, {"assembly"}).value();
    for (const auto& piece : before->parts) {
        if (!world::assignMaterial(inventory, piece.address, {})) {
            return false;
        }
    }
    const world::MaterialContribution stock{{"silicate", 1},
                                            {world::makeBalance(6., 12.).value(), 0, 0, before->parts.front().address}};
    const world::PartIdentity identity{1, 1};
    const world::MovingPart part{{stock}, {cube.centerMeters, {}, {}, {{{}, .5, {{0}}}}}, {.75, {.25, -.5, .125}}, {}};
    if (!world::assignPart(inventory, identity, part)) {
        return false;
    }
    for (const auto& probe : {cube, moved}) {
        const auto sample = world::sampleMaterial(inventory, {}, probe);
        if (!sample || !sample->contacts.empty() || sample->components.size() != 1 || sample->shares.size() != 1 ||
            sample->shares.front().region.owners != std::vector{world::PortionAddress{identity, 0}}) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer
