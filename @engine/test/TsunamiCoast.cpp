#include "geometry/fn/TangentAnchor.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/type/World.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "water/fn/CoastalWaves.hpp"

#include "Expect.hpp"

#include <cmath>
#include <cstdio>

using namespace derivean;

namespace {

planet::World incidentWave(geometry::TangentAnchor& anchor) {
    planet::World sphere;
    auto& planet = sphere.planet;
    planet.ocean.surfaceWater = 1.0;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
    const auto& grid = *planet.grid;
    planet.ocean.oceanWet.assign(size_t(grid.cells), 1);
    planet.topography.elevation.assign(size_t(grid.cells), -4000.0f);
    anchor = geometry::anchorAt(grid.centre[0]);
    int32_t source = grid.neighbors[0][0];
    for (int k = 1; k < grid.degree[0]; ++k) {
        const auto candidate = grid.neighbors[0][k];
        if (geometry::dot(anchor.east, grid.centre[size_t(candidate)]) < geometry::dot(anchor.east, grid.centre[size_t(source)]))
            source = candidate;
    }
    sphere.tsunamis.routes.push_back(tsunami::routeTsunami(planet.grid.get(), planet.ocean, planet.topography.elevation, source));
    sphere.tsunamis.sources.push_back({1, 0, 0.0, 300.0, 2.0, 4000.0, 1e6});
    sphere.instant.seconds = sphere.tsunamis.routes[0].arrival[0].seconds + 200.0;
    // A still-water benchmark with negligible astronomical forcing.
    sphere.sky.sun = {1e20, 0.0, 0.0};
    sphere.sky.moon = {0.0, 1e20, 0.0};
    return sphere;
}

VoxelWorld beach(bool gentle, bool sealed, int offshoreBed = -21) {
    VoxelWorld world;
    for (int z = -144; z <= 144; ++z) {
        for (int x = -144; x <= 40; ++x) {
            const int ground = gentle ? int(std::floor(x / 20.0)) : x < 0 ? offshoreBed : 1;
            setVoxel(world, {x, ground, z}, Material::Granite);
        }
        if (sealed) for (int y = -20; y < 30; ++y) setVoxel(world, {-1, y, z}, Material::Granite);
    }
    return world;
}

int wash(VoxelWorld world, bool gentle) {
    geometry::TangentAnchor anchor;
    auto sphere = incidentWave(anchor);
    const auto wave = tsunami::sampleTsunami(sphere.tsunamis, sphere.planet.grid.get(), sphere.planet.ocean,
                                             sphere.planet.topography.elevation, anchor.up, 2.5, sphere.instant.seconds);
    expect(std::abs(wave.height - 1.1) < 1e-8, "The test uses the +1.10 m incident crest from the review");
    WaterState water{};
    for (int i = 0; i < 256; ++i) {
        stepTsunamiCoast(water, world, sphere, anchor, sphere.instant.seconds);
        ++water.ticks;
        sphere.instant.seconds += WaterTick;
    }
    expect(water.budget.oceanInflow == water.budget.bulk, "All admitted tsunami volume is accounted for once");
    int admitted = 0;
    forEachWater(water, [&](Cell cell, int amount) {
        if (cell.x == 0 && cell.y == (gentle ? 1 : 2) && std::abs(cell.z) < 32) admitted += amount;
    });
    return admitted;
}

} // namespace

void testTsunamiCoast() {
    const int open = wash(beach(false, false), false);
    const int gentle = wash(beach(true, false), true);
    const int sealed = wash(beach(false, true), false);
    const int deep = wash(beach(false, false, -161), false);
    expect(open > 0, "An open +0.25 m shore must admit water without retaining walls");
    expect(gentle > 0, "A 1:20 voxel beach must receive the incoming surge across its first dry tread");
    expect(deep > 0, "A known deep donor below the scan band must still supply the open shore");
    expect(sealed == 0, "A solid dike above the crest must keep the protected voxel dry");

    std::printf("PASS [TsunamiCoast] open=%d gentle=%d deep=%d behind dike=%d water units\n", open, gentle, deep, sealed);
}
