#include "SimulationTestSupport.hpp"
#include "terrain-probe/fn/DescribeTerrain.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runTerrainPointTests() {
    using namespace world;
    int failures = 0;
    const auto grid = buildWorldGrid(3, std::array{800., 900., 1000., 1100., 1200.}, 1000.);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"rock", 1.}}}}, {"start"}).value();
    const Vector3Double direction{1., 0., 0.};
    const auto cell = locateSurfaceCell(*grid, direction);
    const auto deep = columnAddress(*grid, grid->transitionIntervals, cell);
    const auto upper = columnAddress(*grid, grid->transitionIntervals + 1, cell);
    const auto exterior = columnAddress(*grid, grid->transitionIntervals + 2, cell);
    const MaterialContribution rock{{"rock", 1}, {makeBalance(1., 2.).value(), 0, 0, upper}};
    if (!assignMaterial(inventory, upper, std::array{rock}) || !assignMaterial(inventory, exterior, {})) {
        requireSimulationCondition(failures, false, "Assign upper rock and its empty exterior");
        return failures;
    }
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount, -.125);
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount, 2.);
    const TerrainColumn column{
        .surfaceHeightMeters = .875, .floorHeightMeters = -1.125, .ceilingHeightMeters = -.625, .faultMarkerIndex = 0};
    const auto radial = [&](double heightMeters) {
        const auto root = sampleVolume(*grid, {}, direction, -heightMeters).value().address;
        return displacedOwner(inventory, root, grid->planetRadiusMeters + heightMeters);
    };
    const auto check = [&](double heightMeters, bool occupied, bool insideGap, const char* description) {
        const auto owner = terrainOwner(*grid, radial(heightMeters), column, heightMeters);
        const auto view = materialAt(inventory, owner);
        const auto reading = planet::describeTerrain(column, heightMeters, owner, view.state);
        const auto expected = occupied ? upper : exterior;
        requireSimulationCondition(
            failures,
            view.owner == expected && reading.at("ownerAddress") == planet::describeAddress(expected) &&
                reading.at("materialState") == (occupied ? "single" : "empty") &&
                reading.at("containsPoint") == occupied && reading.at("insideGap") == insideGap &&
                reading.at("faultMarkerIndex") == 0 && reading.at("floorHeightMeters") == -1.125 &&
                reading.at("ceilingHeightMeters") == -.625 && reading.at("surfaceHeightMeters") == .875,
            description);
    };
    // These successive heights round to the same absolute radius at each cut.
    check(std::nextafter(-1.125, -2.), true, false, "The last height below -1.125 m belongs to the floor");
    check(-1.125, false, true, "The lower boundary of the gap belongs to the gap");
    check(std::nextafter(-.625, -1.), false, true, "The last height below -0.625 m belongs to the gap");
    check(-.625, true, false, "The ceiling at -0.625 m belongs to the roof");
    check(std::nextafter(.875, 0.), true, false, "The last height below the roof surface belongs to rock");
    check(.875, false, false, "At the surface the outward interval owns the exact boundary");
    requireSimulationCondition(failures, radial(-.625) == upper && radial(.875) == exterior,
                               "The mean cut alone has no local gap or raised roof");
    requireSimulationCondition(failures,
                               terrainOwner(*grid, radial(-99.), column, -99.) == deep &&
                                   terrainOwner(*grid, radial(-98.), column, -98.) == upper,
                               "A raised base at -98 m retains its own boundary and deeper stock");
    const auto plain = planet::describeTerrain({.surfaceHeightMeters = -.5}, -.75, upper, MaterialState::Single);
    requireSimulationCondition(failures,
                               plain.at("faultMarkerIndex").is_null() && plain.at("floorHeightMeters").is_null() &&
                                   plain.at("ceilingHeightMeters").is_null() &&
                                   plain.at("depthBelowSurfaceMeters") == .25 && plain.at("containsPoint") &&
                                   !plain.at("insideGap"),
                               "A smooth column has a local depth and no invented gap or marker");
    return failures;
}

} // namespace derivean::simulation::test
