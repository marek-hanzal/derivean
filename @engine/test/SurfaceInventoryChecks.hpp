#pragma once

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceVoxel.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::engine::surfaceExplorer {

inline bool verifyInventoryRelief(double radiusMeters, double gravityMetersPerSecondSquared) {
    world::MaterialInventory inventory;
    const auto grid = world::buildWorldGrid(
        world::planetPanelWidth, std::array{radiusMeters / 2., radiusMeters, 1.25 * radiusMeters}, radiusMeters);
    inventory.grid = grid;
    const auto reference = prepareSurfaceRelief(inventory);
    if (!reference || !reference->planetaryCells || !reference->planetaryCells->isUniformElevation ||
        reference->planetaryCells->cellColumns.size() != world::planetSurfaceCellCount) {
        return false;
    }

    auto& shifts = inventory.surfaceDisplacementsMeters;
    shifts.resize(grid->totalCellCount);
    shifts.front() = std::nextafter(0.0625, 0.);
    shifts.back() = -shifts.front();
    if (prepareSurfaceRelief(inventory, reference) != reference) {
        return false;
    }
    shifts.front() = 0.0625;
    shifts.back() = -0.0625;
    constexpr std::size_t site = 2681;
    shifts[site] = -3210.071;
    shifts[site + 1] = 4321.057;
    const auto basin = prepareSurfaceRelief(inventory, reference);
    if (!basin || !basin->planetaryCells || basin->revision != reference->revision + 1) {
        return false;
    }
    const auto& relief = *basin->planetaryCells;
    if (relief.isUniformElevation || relief.minimumTopLayer != -25681 || relief.maximumTopLayer != 34568 ||
        relief.cellColumns.front().topLayer != 1 || relief.cellColumns.back().topLayer != -1) {
        std::fprintf(stderr, "Expected voxel extrema -25681/34568 and ties +1/-1, got %d/%d and %d/%d\n",
                     relief.minimumTopLayer, relief.maximumTopLayer, relief.cellColumns.front().topLayer,
                     relief.cellColumns.back().topLayer);
        return false;
    }
    // A changed interior column with unchanged extrema must invalidate the old terrain.
    shifts[site] = -3210.07;
    if (prepareSurfaceRelief(inventory, basin) != basin) {
        return false;
    }
    shifts[site - 1] = -0.125;
    const auto changed = prepareSurfaceRelief(inventory, basin);
    if (!changed || changed == basin || relief.cellColumns[site - 1].topLayer != 0 ||
        changed->planetaryCells->cellColumns[site - 1].topLayer != -1) {
        return false;
    }
    shifts[site] = 4321.01;
    const auto plateau = prepareSurfaceRelief(inventory, changed);
    if (!plateau) {
        return false;
    }
    const auto point = grid->cellDirections.at(site);
    auto explorer = placeSurfaceExplorer({point.coordinateX, point.coordinateY, point.coordinateZ});
    SurfacePlayerCollision collision;
    const auto checkLanding = [&](const SurfaceRelief& terrain, double expectedMeters) {
        const double ground = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &terrain);
        const auto foot = captureFootVoxel(explorer, *grid, ground);
        const auto view = readSurfaceExplorerView(explorer, radiusMeters, &terrain);
        // Normalization at planetary radii can move the cube center by several binary64 ulps.
        constexpr double toleranceMeters = 5.e-9;
        if (ground != expectedMeters ||
            std::abs(world::computeVectorLength(foot.centerMeters) - radiusMeters - expectedMeters) > toleranceMeters ||
            view.eyeMeters.y != expectedMeters + eyeHeightMeters) {
            std::fprintf(stderr, "Cell %zu ground %.12g m, eye %.12g m, expected %.12g m and %.12g m\n", site, ground,
                         view.eyeMeters.y, expectedMeters, expectedMeters + eyeHeightMeters);
            return false;
        }
        // Jumping requires a real contact at the new roof. Clamping altitude alone cannot launch a jump.
        const auto move = [&](double seconds, bool jump) {
            advanceSurfaceExplorer(collision, explorer, {.jump = jump}, radiusMeters, gravityMetersPerSecondSquared,
                                   100000., seconds, &terrain);
        };
        move(0.25, true);
        const bool rose = explorer.altitudeMeters > 0.5;
        move(1., false);
        return rose && explorer.altitudeMeters == 0. && explorer.radialVelocityMetersPerSecond == 0.;
    };
    if (!checkLanding(*reference, 0.) || !checkLanding(*basin, -3210.125) || !checkLanding(*plateau, 4321.)) {
        return false;
    }
    explorer.flying = true;
    explorer.altitudeMeters = 2.;
    reconcileSurfaceSupport(explorer, radiusMeters, *plateau, *basin);
    if (explorer.altitudeMeters != 7533.125) {
        return false;
    }
    explorer.flying = false;
    explorer.altitudeMeters = 1.;
    explorer.radialVelocityMetersPerSecond = -2.;
    reconcileSurfaceSupport(explorer, radiusMeters, *basin, *plateau);
    if (explorer.altitudeMeters != 0. || explorer.radialVelocityMetersPerSecond != 0.) {
        return false;
    }
    reconcileSurfaceSupport(explorer, radiusMeters, *plateau, *basin);
    if (explorer.altitudeMeters != 0.) {
        return false;
    }

    shifts.front() = std::numeric_limits<double>::quiet_NaN();
    if (prepareSurfaceRelief(inventory, plateau)) {
        return false;
    }
    shifts.front() = 0.;
    shifts.pop_back();
    if (prepareSurfaceRelief(inventory, plateau)) {
        return false;
    }
    shifts.clear();
    const auto reset = prepareSurfaceRelief(inventory, plateau);
    return reset && reset != plateau && reset->planetaryCells->isUniformElevation && checkLanding(*reset, 0.);
}

} // namespace derivean::engine::surfaceExplorer
