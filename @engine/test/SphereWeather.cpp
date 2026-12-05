#include "game/fn/SphereClouds.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "Expect.hpp"

#include <algorithm>
#include <cmath>

using namespace derivean;

void testSphereWeatherProjection() {
    auto world = planet::makeWorld(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(3, 3, 5), 12);
    std::fill(world.air.precipitation.begin(), world.air.precipitation.end(), 5e-7);
    const auto anchor = geometry::anchorAt(geometry::normalized(geometry::Vec3{-0.2, -0.8, 0.6}));
    const double time = world.instant.seconds;
    const auto a = projectSphereClouds(world, anchor, 0.0, 0.0, time);
    const auto b = projectSphereClouds(world, anchor, a.field.cell, 0.0, time);
    expect(a.field.rain.size() == b.field.rain.size() && a.origin[0] + a.field.cell == b.origin[0],
           "weather projection fixture shifts by one cell");
    const int n = a.field.size;
    for (int z = 0; z < n; ++z) {
        for (int x = 1; x < n; ++x) {
            const size_t ai = size_t(z * n + x), bi = ai - 1;
            expect(a.field.rain[ai] == b.field.rain[bi] && a.field.snow[ai] == b.field.snow[bi],
                   "moving the projection preserves rain and snow at all shared world positions");
            expect(std::abs(double(a.field.rain[ai]) + a.field.snow[ai] - 5e-4) < 1e-10,
                   "projected precipitation equals the source rate");
        }
    }
}
