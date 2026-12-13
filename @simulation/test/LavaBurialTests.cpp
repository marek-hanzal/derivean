#include "SimulationTestSupport.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-underthrust/fn/UnderthrustFloor.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"

#include <cmath>
#include <format>
#include <memory>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr world::UnderthrustSection mark{100., 50., 1000., 0., 12., radius, radius, radius - 1000.};

// Direct cubic inversion and integration, independent of the terrain's
// near-surface Newton solve. Allow 16 binary64 spacings at the reference
// radius for the cube roots, Cartesian radii and four differenced faces.
constexpr double tolerance = 16. * 0x1p-30;

double radial(double volumePerArea) {
    return std::cbrt(radius * radius * (radius + 3. * volumePerArea)) - radius;
}

double volume(double absoluteRadius) {
    return (absoluteRadius * absoluteRadius * absoluteRadius / (radius * radius) - radius) / 3.;
}

void checkSurface(int& failures) {
    const world::TerrainColumn sheet{.surfaceHeightMeters = radial(4.), .surfaceLavaThicknessMeters = 4.};
    const auto buried = world::underthrustColumn(mark, 0., sheet).value();
    requireSimulationNear(failures, "4 m sheet on the reference sphere", volume(buried.outer.topRadiusMeters), 0.,
                          tolerance, "m³/m²");
    // Open mouth at -10. The sheet adds 3, the channel floor adds 10.
    // The remaining 2 are either solid or a 1.5 gap below a 0.5 roof.
    for (double gap : {0., 1.5}) {
        const auto label = std::format("Mouth with {} m gap", gap);
        const world::TerrainColumn mouth{.surfaceHeightMeters = radial(5.),
                                         .floorHeightMeters = radial(3.),
                                         .ceilingHeightMeters = radial(3. + gap),
                                         .surfaceLavaThicknessMeters = 15. - gap};
        const auto column = world::underthrustColumn(mark, 0., mouth).value();
        requireSimulationCondition(failures, !column.inner, (label + " excludes new roof").c_str());
        requireSimulationNear(failures, (label + " original floor").c_str(), volume(column.outer.topRadiusMeters), -10.,
                              tolerance, "m³/m²");
        requireSimulationNear(failures, (label + " 12 m below old floor").c_str(),
                              volume(column.outer.bottomRadiusMeters), -22., tolerance, "m³/m²");
    }
    auto shallow = mark;
    shallow.baseRadiusMeters = radius + radial(-11.);
    requireSimulationCondition(failures, !world::underthrustColumn(shallow, 0., sheet),
                               "A 4 m deposit cannot enlarge the 11 m available to a 12 m mark");
}

void checkUndercut(int& failures) {
    // At the reference bed the old lip occupies [-5,2) and the original
    // floor is at -10. A sheet raises all three faces. Fill grows only
    // from the floor, up to 5 m even when the channel centre is deeper.
    for (double sheet : {0., 3., 8.}) {
        for (double fill : {0., 2., 5.}) {
            const auto label = std::format("Sheet {} m, infill {} m", sheet, fill);
            const world::TerrainColumn terrain{.surfaceHeightMeters = radial(sheet + 2.),
                                               .floorHeightMeters = radial(sheet - 10. + fill),
                                               .ceilingHeightMeters = radial(sheet - 5.),
                                               .surfaceLavaThicknessMeters = sheet,
                                               .undercutLavaThicknessMeters = fill};
            const auto column = world::underthrustColumn(mark, 0., terrain).value();
            requireSimulationCondition(failures, column.inner.has_value() == (sheet < 7.),
                                       (label + " old roof below deposit").c_str());
            double total = volume(column.outer.topRadiusMeters) - volume(column.outer.bottomRadiusMeters);
            if (column.inner) {
                requireSimulationNear(failures, (label + " underside of lip").c_str(),
                                      volume(column.outer.bottomRadiusMeters), sheet - 5., tolerance, "m³/m²");
                requireSimulationNear(failures, (label + " start below infill").c_str(),
                                      volume(column.inner->topRadiusMeters), sheet - 10., tolerance, "m³/m²");
                total += volume(column.inner->topRadiusMeters) - volume(column.inner->bottomRadiusMeters);
            }
            requireSimulationNear(failures, (label + " retained thickness").c_str(), total, 12., tolerance, "m³/m²");
            requireSimulationNear(failures, (label + " top of older rock").c_str(),
                                  volume(column.outer.topRadiusMeters), sheet < 7. ? 2. : -3., tolerance, "m³/m²");
        }
    }
}

void checkInfillCuts(int& failures) {
    // At R = 1024 the interval [0,3) has exactly representable volume
    // 3 + 9/R + 9/R² per reference area. Both cuts have an outward owner.
    constexpr double reference = 1024.;
    constexpr double fill = 3. + 9. / reference + 9. / (reference * reference);
    const world::TerrainColumn closed{.surfaceHeightMeters = 4.,
                                      .floorHeightMeters = 3.,
                                      .ceilingHeightMeters = 3.,
                                      .undercutLavaThicknessMeters = fill};
    const auto inside = [&](double height) {
        return world::insideUndercutLava(closed, reference, height);
    };
    requireSimulationCondition(failures, !inside(-0x1p-40) && inside(0.) && inside(0x1p-40),
                               "The fill owns the original floor");
    requireSimulationCondition(failures, inside(std::nextafter(3., 0.)) && !inside(3.) && !inside(3.5),
                               "The old roof owns the sealed ceiling");
    auto invalid = closed;
    invalid.undercutLavaThicknessMeters = -1.;
    requireSimulationCondition(failures, !world::underthrustColumn(mark, 0., invalid),
                               "A negative fill cannot expand the old host");
}

void checkBuriedPoint(int& failures) {
    constexpr std::uint32_t host = 27;
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, radius);
    auto inventory = planet::makeInitialInventory(grid, 42).value();
    const auto root = world::columnAddress(*grid, grid->transitionIntervals + 3, host);
    const auto mass = world::materialAt(inventory, root).portions.front().balance.mass;
    const double area = 400. * world::interfaceSector(*grid, host, 1).value().edgeLengthMeters;
    inventory.underthrusts = {{host, 1, 143, mass / 1'000'000, area}};
    const auto up = world::interfaceDirection(*grid, host, 1, area / 2.).value();
    const world::Vector3Double strike{0., 0., 1.};
    const auto normal = world::computeCrossProduct(strike, up);
    const auto ray = world::normalizeVector(world::addVectors(up, world::scaleVector(normal, 2. / radius)));
    const auto marked = [&](world::Vector3Double direction, double height) {
        return world::underthrustAtPoint(inventory, world::scaleVector(direction, radius + height)) != nullptr;
    };
    for (double fill : {2., 6.}) {
        const auto label = std::format("143/27 with {} m centre fill", fill);
        auto terrain = std::make_shared<world::Terrain>();
        terrain->radiusMeters = radius;
        terrain->base.panelWidth = grid->panelWidth;
        terrain->rifts.push_back({.frame = {world::scaleVector(up, radius), {normal, strike, up}},
                                  .halfLengthMeters = 16.,
                                  .halfMouthMeters = 1.,
                                  .halfBaseMeters = 3.,
                                  .overlapMeters = 10.,
                                  .flankWidthMeters = 20.,
                                  .tipLengthMeters = 4.});
        if (!world::indexRifts(*terrain, *grid)) {
            throw std::runtime_error("Cannot index the channel over the 143/27 contact");
        }
        terrain->rifts.front().lava.fillMeters = fill;
        inventory.terrain = terrain;
        const auto column = world::terrainColumn(*terrain, ray);
        requireSimulationCondition(failures,
                                   world::hasTerrainGap(column) == (fill < 5.) && world::terrainContains(column, -9.) &&
                                       !marked(ray, -9.),
                                   (label + " solid infill at -9 m has no origin from 143").c_str());
        requireSimulationCondition(failures, marked(ray, -1.) && marked(ray, -11.) && !marked(ray, -7.),
                                   (label + " stays above and below the former void").c_str());
        requireSimulationCondition(failures,
                                   world::terrainContains(world::terrainColumn(*terrain, up), -9.) &&
                                       !marked(up, -9.) && marked(up, -11.),
                                   (label + " the older floor alone records the crossing").c_str());
    }
}

} // namespace

int runLavaBurialTests() {
    int failures{};
    checkSurface(failures);
    checkUndercut(failures);
    checkInfillCuts(failures);
    checkBuriedPoint(failures);
    return failures;
}

} // namespace derivean::simulation::test
