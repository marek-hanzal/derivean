#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "lava-drainage/fn/DrainLava.hpp"
#include "lava-foundation/fn/LavaFoundation.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radius = 96. / std::numbers::pi;
constexpr unsigned width = 8;
constexpr double density = 2500.;
constexpr planet::ChannelSupport support{25'000., 300'000.}; // Exact failure load for a 2 m span and 0.25 m roof.

const world::WorldGrid& grid() {
    static const auto model = world::buildWorldGrid(width, std::array{radius, 2. * radius}, radius);
    if (!model) {
        throw std::runtime_error("Cannot build lava channel grid");
    }
    return *model;
}

// Along the central meridian of panel +Z, one patch spans exactly 6 m.
// The tips are 8 m from the source, across the next cell boundary.
world::Terrain channel(double tipDropMeters, bool ridge = false) {
    world::Terrain terrain{};
    terrain.radiusMeters = radius;
    terrain.base.panelWidth = width;
    terrain.base.patches.resize(grid().totalCellCount);
    terrain.lava.offsets.resize(grid().totalCellCount + 1);
    terrain.lava.maximumThicknessMeters.resize(grid().totalCellCount);
    const auto bed = [&](unsigned row) {
        if (ridge && row > 4) {
            return row == 5 ? 2. : -10.;
        }
        return (4. - row) * 6. * tipDropMeters / 8.;
    };
    for (unsigned row = 0; row < width; ++row) {
        for (unsigned column = 0; column < width; ++column) {
            auto& patch = terrain.base.patches[world::surfaceIndex(width, 4, column, row)];
            patch.cornerThicknessMeters = {bed(row), bed(row), bed(row + 1), bed(row + 1)};
        }
    }
    const world::MaterialFrame frame{{0., 0., radius}, {world::Vector3Double{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
    terrain.rifts.push_back({0, frame, 8., 1., 2., 4., 2., 16., 4.});
    if (!world::indexRifts(terrain, grid())) {
        throw std::runtime_error("Cannot index lava channel");
    }
    return terrain;
}

world::QuantityCount mass(double kilograms) {
    return world::makeBalance(kilograms, 0.).value().mass;
}

planet::LavaPulse supply(const world::Terrain& terrain, double kilograms = 330'000.) {
    const auto amount = world::makeBalance(kilograms, kilograms * 2.e6).value();
    const auto centre = terrain.rifts.front().frame.axes[2];
    return {.cellIndex = world::locateSurfaceCell(grid(), centre),
            .delivered = {amount.mass, amount.internalEnergy},
            .durationSeconds = 3600.,
            .liquidTemperatureKelvin = 1600.,
            .groundTemperatureKelvin = 300.,
            .densityKilogramsPerCubicMeter = density,
            .outletHeightMeters = world::terrainColumn(terrain, centre).surfaceHeightMeters,
            .gravityMetersPerSecondSquared = 10.,
            .viscosityPascalSeconds = 1000.,
            .cooling = {.roofMeters = .25, .floorMeters = .125, .skinTemperatureKelvin = 1000.}};
}

void checkOutlet(int& failures, double drop) {
    auto terrain = channel(drop);
    auto pulse = supply(terrain);
    auto& rift = terrain.rifts.front();
    double gap{};
    requireSimulationCondition(failures, planet::drainLava(terrain, rift, {}, support, pulse, gap),
                               "One hour discharge from the supported channel");
    // A 12 m² trapezoid and 2 m² neck for 8 m of strike hold 112 m³.
    // The lip is -1 m and the ceiling -1.25 m. A sill at -1.75 m
    // releases 0.5 m over 16 m². Bound roundoff from the spherical
    // chart and radial inverse by 1e-11 m³ at this 112 m³ scale.
    requireSimulationNear(failures, "1.75 m descending bed, either direction", gap, 8., 1.e-11, "m³");
    requireSimulationNear(failures, "Escaped liquid", world::massKilograms({.mass = pulse.drainedMass}), 20'000.,
                          density * 1.e-11, "kg");
    const auto mobile = pulse.delivered.mass - pulse.roofMass - pulse.floorMass;
    requireSimulationCondition(failures,
                               pulse.roofMass == mass(10'000.) && pulse.floorMass >= 0 && pulse.drainedMass > 0 &&
                                   mobile == mass(50'000.) + pulse.drainedMass,
                               "Only overflow and drained counts remain mobile");
    planet::FaultState faults;
    faults.markers.resize(1);
    faults.markers.front().response.fractured = true;
    const world::LavaDeposit deposit{
        .floorMass = pulse.floorMass, .roofMass = pulse.roofMass, .gapVolumeCubicMeters = gap};
    requireSimulationCondition(failures,
                               planet::projectLava(terrain, grid(), faults, {std::span{&deposit, 1}, density}) &&
                                   world::hasTerrainGap(world::terrainColumn(terrain, rift.frame.axes[2])),
                               "Read-only refit accepts the exact deposit and publishes the void");
}

void checkStops(int& failures) {
    auto terrain = channel(0.);
    const auto blocked = [&](planet::LavaPulse pulse, const char* cause, planet::ChannelSupport strength = support) {
        double gap = -1.;
        requireSimulationCondition(failures,
                                   planet::drainLava(terrain, terrain.rifts.front(), {}, strength, pulse, gap) &&
                                       pulse.floorMass == mass(280'000.) && !pulse.roofMass && !pulse.drainedMass &&
                                       gap == 0.,
                                   cause);
    };
    blocked(supply(terrain), "Flat bed, both tips above the ceiling");
    terrain = channel(1.25);
    blocked(supply(terrain), "Sill level with the underside of the roof");
    terrain = channel(2., true);
    blocked(supply(terrain), "Tip at -2 m behind a -1 m sill at 6 m along strike");
    terrain = channel(1.75);
    blocked(supply(terrain), "One strength rounding below the bending limit",
            {support.weightNewtonsPerCubicMeter, std::nextafter(support.tensileStrengthPascals, 0.)});
    auto stationary = supply(terrain);
    stationary.gravityMetersPerSecondSquared = 0.;
    blocked(stationary, "No gravity to drive drainage");
    auto cold = supply(terrain);
    cold.liquidTemperatureKelvin = 1300.;
    blocked(cold, "Core below the surface solidus");
    auto frozen = supply(terrain);
    frozen.cooling.floorMeters = 4.75;
    blocked(frozen, "Upper and lower thermal fronts meet");
    auto shortfall = supply(terrain);
    shortfall.delivered.mass = mass(280'000.) - 1;
    double gap{};
    requireSimulationCondition(failures,
                               planet::drainLava(terrain, terrain.rifts.front(), {}, support, shortfall, gap) &&
                                   shortfall.floorMass == shortfall.delivered.mass && !shortfall.roofMass &&
                                   !shortfall.drainedMass && gap == 0.,
                               "One count short of the low lip, no unsupported bridge");
}

void checkLimits(int& failures) {
    auto terrain = channel(3.);
    auto& rift = terrain.rifts.front();
    auto fast = supply(terrain);
    double gap{};
    requireSimulationCondition(failures,
                               planet::drainLava(terrain, rift, {}, support, fast, gap) &&
                                   fast.floorMass == mass(240'000.) && gap == 12.,
                               "Large drop stops exactly at the 96 m³ overlap volume");
    fast.durationSeconds = 1.;
    auto slow = fast;
    slow.viscosityPascalSeconds *= 10.;
    requireSimulationCondition(failures,
                               planet::drainLava(terrain, rift, {}, support, fast, gap) &&
                                   planet::drainLava(terrain, rift, {}, support, slow, gap) && slow.drainedMass > 0 &&
                                   slow.drainedMass < fast.drainedMass && fast.drainedMass < mass(30'000.),
                               "One second and higher viscosity limit the covered discharge");
    rift.lava.fillMeters = 4.25;
    const world::LavaDeposit opening{.floorMass = mass(250'000.)};
    auto next = supply(terrain, 80'000.);
    requireSimulationCondition(failures,
                               planet::drainLava(terrain, rift, opening, support, next, gap) &&
                                   next.floorMass == mass(5000.) && next.roofMass == mass(10'000.) &&
                                   next.drainedMass == mass(15'000.) && gap == 6.,
                               "Cooling starts on 100 m³ of old floor, only 2 new m³ freeze below the gap");
    const auto accepted = next;
    requireSimulationCondition(failures,
                               !planet::drainLava(terrain, rift, {.roofMass = 1}, support, next, gap) &&
                                   next == accepted && gap == 6.,
                               "A second pulse cannot pierce an existing roof or change outputs on failure");
}

} // namespace

int runLavaDrainageTests() {
    int failures{};
    checkOutlet(failures, 1.75);
    checkOutlet(failures, -1.75);
    checkStops(failures);
    checkLimits(failures);
    return failures;
}

} // namespace derivean::simulation::test
