#include "SimulationTestSupport.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"

namespace derivean::simulation::test {

int runMantleExchangeTests() {
    using namespace planet;
    int failures{};
    constexpr ColumnValues mass{1., 2., 1., 4.};
    std::array<SilicateMeltingInterval, mantleLayers> intervals;
    intervals.fill({1000., 1400.});
    ColumnHeat heat{};
    auto transfer = [&](std::size_t layer) {
        return world::internalEnergyJoules({.internalEnergy=heat[layer]});
    };
    // Two solid reservoirs. Solve q = K * (300 K - q/1000 - q/2000).
    requireSimulationCondition(failures, mixColumn(mass, {800000.,1000000.,2000000.,2400000.},
                              intervals,{2000.,0.,0.},heat) && !heat[1] && !heat[2],
                              "Only the connected pair conducts");
    requireSimulationNear(failures, "Binary reservoir, 2000 J/K", transfer(0), 150000., 1.e-9, "J");

    // Manufacture the input from an independent end state. Final temperatures
    // 1700, 1300, 1200, 800 K give 200, 100, 800 kJ through the three faces.
    // The third parcel crosses liquidus, the second is partially molten.
    requireSimulationCondition(failures, mixColumn(mass,{2300000.,3100000.,2100000.,2400000.},
                               intervals,{500.,1000.,2000.},heat), "Solve coupled fusion across all layers");
    constexpr std::array expected{200000.,100000.,800000.};
    for (std::size_t index = 0; index < expected.size(); ++index) {
        requireSimulationNear(failures, "Manufactured latent heat column", transfer(index), expected[index], 2.e-9, "J");
    }

    // In the fast limit the final 8 kg share 9.6 MJ. The slope in the
    // melting interval is 2000 J/(kg K), hence equilibrium at 1100 K.
    requireSimulationCondition(failures, mixColumn(mass,{3800000.,3200000.,1400000.,1200000.},
                               intervals,{1.e25,1.e25,1.e25},heat), "Fast overturn crosses both phase boundaries");
    requireSimulationNear(failures, "Rapid equilibration, deep source", transfer(0), 2600000., 1.e-8, "J");
    requireSimulationNear(failures, "Rapid equilibration, upper sink", transfer(2), 3600000., 1.e-8, "J");
    requireSimulationCondition(failures, mixColumn(mass,{1000000.,2000000.,1000000.,4000000.},
                               intervals,{2.e3,1.e30,6.e8},heat) && heat == ColumnHeat{},
                               "A uniform solidus stays at rest across a conductance contrast");
    return failures;
}

} // namespace derivean::simulation::test
