#include "SimulationTestSupport.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"

namespace derivean::simulation::test {

int runMantleExchangeTests() {
    using namespace planet;
    int failures{};
    constexpr ColumnValues mass{1., 2., 1., 4.};
    ColumnHeat heat{};
    auto transfer = [&](std::size_t layer) {
        return world::internalEnergyJoules({.internalEnergy = heat[layer]});
    };
    // Two solid reservoirs. Solve q = K * (300 K - q/1000 - q/2000).
    requireSimulationCondition(
        failures, mixColumn(mass, {800000., 500000., 2000000., 600000.}, {2000., 0., 0.}, heat) && !heat[1] && !heat[2],
        "Only the connected pair conducts");
    requireSimulationNear(failures, "Binary reservoir, 2000 J/K", transfer(0), 150000., 1.e-9, "J");

    // In face joules the three rows are [7/4,-1/4,0], [-1/2,5/2,-1],
    // [0,-2,7/2], with right hand side [375,-550,3000] kJ.
    requireSimulationCondition(failures,
                               mixColumn(mass, {2300000., 1550000., 2100000., 600000.}, {500., 1000., 2000.}, heat),
                               "Solve coupled fusion across all layers");
    constexpr std::array expected{3200000. / 13., 2900000. / 13., 12800000. / 13.};
    for (std::size_t index = 0; index < expected.size(); ++index) {
        requireSimulationNear(failures, "Manufactured latent heat column", transfer(index), expected[index], 2.e-9,
                              "J");
    }

    // In the fast limit the final 8 kg share 9.6 MJ. The slope in the
    // melting interval is 2000 J/(kg K), hence equilibrium at 1100 K.
    requireSimulationCondition(failures,
                               mixColumn(mass, {3800000., 1600000., 1400000., 300000.}, {1.e25, 1.e25, 1.e25}, heat),
                               "Fast overturn crosses both phase boundaries");
    requireSimulationNear(failures, "Rapid equilibration, deep source", transfer(0), 2600000., 1.e-8, "J");
    requireSimulationNear(failures, "Rapid equilibration, upper sink", transfer(2), 3600000., 1.e-8, "J");
    requireSimulationCondition(failures,
                               mixColumn(mass, {1000000., 1000000., 1000000., 1000000.}, {2.e3, 1.e30, 6.e8}, heat) &&
                                   heat == ColumnHeat{},
                               "A uniform solidus stays at rest across a conductance contrast");
    // The upper reservoir at 1700 K is half molten. The bottom one at
    // 1800 K is solid. An overturn sends the larger u down despite the
    // opposing sensible flux. Solve q = 2 kg * (-100 kJ/kg - 1.5 q/kg).
    const SilicateMeltingInterval deep{2000., 2400.};
    const SilicateMeltingInterval shallow{1500., 1900.};
    constexpr ColumnValues inputs{1800000., 1900000., 2000000., 600000.};
    const auto lower = silicateThermalState(inputs[0], deep).value();
    const auto upper = silicateThermalState(inputs[1], shallow).value();
    requireSimulationCondition(failures,
                               lower.temperatureKelvin == 1800. && upper.temperatureKelvin == 1700. &&
                                   lower.meltMassFraction == 0. && upper.meltMassFraction == 0.5 &&
                                   mixColumn(mass, inputs, {2000., 0., 0.}, heat),
                               "Overturn carries the local latent energy through a pressure contrast");
    requireSimulationNear(failures, "Two phases, 100 K upward, half-melt downward", transfer(0), -50000., 1.e-9, "J");
    requireSimulationCondition(failures,
                               !mixColumn({1., 0., 1., 1.}, inputs, {0., 0., 0.}, heat) &&
                                   !mixColumn(mass, inputs, {-1., 0., 0.}, heat),
                               "Require positive masses and nonnegative exchange");
    return failures;
}

} // namespace derivean::simulation::test
