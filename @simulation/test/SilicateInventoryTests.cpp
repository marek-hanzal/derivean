#include "SimulationTestSupport.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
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
    // Reference law (InitialSilicate.hpp). The solid is 100 K below 1393.811 K at 1000 J/(kg K).
    // For liquid at 3600 K, h = 1000*(2014.497-1393.811) + 400000 + 2070*(3600-2014.497) J/kg.
    // The two portions have different masses and have not equilibrated.
    for (std::uint32_t index = 0; index < grid->totalCellCount; ++index) {
        const auto address = world::columnAddress(*grid, layer.radialIndex, index);
        const double mass = index == 0 ? 2. : 3.;
        const std::array parts{
            world::MaterialContribution{magma::retainedSilicateIdentity(),
                                        {world::makeBalance(mass, -100000. * mass).value(), 0, 0, address}},
            world::MaterialContribution{magma::retainedSilicateIdentity(),
                                        {world::makeBalance(3., 3. * 4302677.21).value(), 0, 0, address}}};
        if (!world::assignMaterial(*stock, address, parts)) {
            requireSimulationCondition(failures, false, "Assign two independent portions");
            return failures;
        }
    }
    if (!magma::refreshMagmaOcean(projection, *stock)) {
        requireSimulationCondition(failures, false, "Project multiple portions");
        return failures;
    }
    const auto& column = projection.cells.front();
    requireSimulationNear(failures, "Actual portion mass", column.silicateMassKilograms, 5., 1e-13, "kg");
    requireSimulationNear(failures, "Stored oxygen", column.elements[chemistry::oxygen], 3., 1e-13, "kg");
    requireSimulationNear(failures, "Independent phase inversion", column.meltFraction, .6, 1e-12, "1");
    requireSimulationNear(failures, "Mass-weighted potential temperature", column.potentialTemperatureKelvin,
                          (2. * 1293.811 + 3. * 3600.) / 5., 1e-8, "K");
    const auto expectedMass = 6. * grid->totalCellCount - 1.;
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
