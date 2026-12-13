#include "SimulationTestSupport.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::test {

int runSilicateInventoryTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(2, std::array{2., 3., 5.}, 3.);
    chemistry::ElementMasses amounts{};
    amounts[chemistry::oxygen] = 3.;
    amounts[chemistry::silicon] = 2.;
    auto stock = magma::silicateInventory(grid, amounts);
    if (!stock) {
        requireSimulationCondition(failures, false, "Build two-portion silicate test");
        return failures;
    }
    magma::MagmaOcean projection;
    projection.referencePotentialTemperatureKelvin = 1800.;
    auto& layer = projection.layers.emplace_back();
    layer.radialIndex = grid->transitionIntervals;
    layer.shell.referenceTemperatureKelvin = 1800.;
    layer.shell.temperatureResponseToPotentialTemperature = 1.;
    layer.shell.referenceDensityKilogramsPerCubicMeter = 3600.;
    // Two independent samples with identical composition, distinct phase and physical support.
    const auto solid = magma::silicateAtPressure(1.e7, 1293.811).value();
    const auto melt = magma::silicateAtPressure(1.e7, 3600.).value();
    layer.shell.samplePressurePascals = 1.e7;
    double expectedMass = 0.;
    for (std::uint32_t index = 0; index < grid->totalCellCount; ++index) {
        const auto address = world::columnAddress(*grid, layer.radialIndex, index);
        const auto& state = index % 2 ? solid : melt;
        const double mass = world::volumeCubicMeters(*grid, address) * state.densityKilogramsPerCubicMeter;
        expectedMass += mass;
        const world::MaterialContribution part{
            magma::retainedSilicateIdentity(),
            {world::makeBalance(mass, mass * state.internalEnergyJoulesPerKilogram).value(), 0, 0, address}};
        if (!world::assignMaterial(*stock, address, std::span(&part, 1))) {
            return failures + 1;
        }
    }
    if (!magma::refreshMagmaOcean(projection, *stock)) {
        return failures + 1;
    }
    requireSimulationNear(failures, "Stored oxygen", projection.elements[chemistry::oxygen], .6 * expectedMass,
                          1.e-12 * expectedMass, "kg");
    requireSimulationNear(failures, "Liquid", projection.cells[0].meltFraction, 1., 1.e-12, "1");
    requireSimulationNear(failures, "Solid", projection.cells[1].meltFraction, 0., 1.e-12, "1");
    requireSimulationNear(failures, "Liquid temperature", layer.cells[0].temperatureKelvin, 3600., 1.e-7, "K");
    stock->compositions.push_back({{{"unrelated constituent", 1.}}});
    projection.silicateMassKilograms = 0.;
    requireSimulationCondition(
        failures, magma::refreshMagmaOcean(projection, *stock) && projection.silicateMassKilograms == expectedMass,
        "An unrelated recipe cannot invalidate or change silicate stock");
    world::writableBlock(*stock, world::columnAddress(*grid, layer.radialIndex, 0)).portions.front().composition = 1;
    requireSimulationCondition(failures, !magma::refreshMagmaOcean(projection, *stock),
                               "An unsupported recipe in a silicate portion must be rejected");
    return failures;
}

} // namespace derivean::simulation::test
