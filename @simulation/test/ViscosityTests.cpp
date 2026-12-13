#include "SimulationTestSupport.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "magma/fn/SilicateViscosity.hpp"

#include <cmath>

namespace derivean::simulation::test {

int runViscosityTests() {
    using namespace magma;
    int failures = 0;
    // Independent mid-mantle molecular dynamics result, Karki & Stixrude, Fig. 3.
    requireSimulationNear(failures, "Liquid MgSiO3 at 70 GPa and 4000 K", std::exp(liquidLogViscosity(70.0e9, 4000.0)),
                          0.048, 0.010, "Pa s");
    requireSimulationNear(failures, "Geometric mean at critical melt fraction",
                          dynamicViscosityPascalSeconds(0.4, std::log(0.1)), 1.0e10, 0.001, "Pa s");
    const auto interval = meltingInterval(36.e9).value();
    double previous = 1.e22;
    bool decreasing = true;
    for (unsigned index = 0; index <= 100; ++index) {
        const double fraction = index / 100.;
        const double temperature = std::lerp(interval.solidusKelvin, interval.liquidusKelvin, fraction);
        const auto mixture = silicateViscosity(36.e9, {0., temperature, fraction}, interval);
        decreasing &= mixture.effectivePascalSeconds > 0. && mixture.effectivePascalSeconds < previous &&
                      !mixture.extrapolatedLiquidViscosity;
        previous = mixture.effectivePascalSeconds;
    }
    requireSimulationCondition(failures, decreasing, "A warming mixture softens across the entire melting interval");
    const auto liquid = silicateViscosity(36.e9, {0., 4000., 1.}, interval);
    requireSimulationCondition(failures, liquid.effectivePascalSeconds < previous,
                               "Hot liquid follows its own temperature");
    const auto surface = meltingInterval(0.).value();
    requireSimulationCondition(
        failures,
        silicateViscosity(0., {0., 2999., 1.}, surface).extrapolatedLiquidViscosity &&
            !silicateViscosity(0., {0., 3000., 1.}, surface).extrapolatedLiquidViscosity &&
            silicateViscosity(136.e9, {0., 5400., 1.}, meltingInterval(136.e9).value()).extrapolatedLiquidViscosity,
        "Report use outside the dry melt viscosity envelope");
    return failures;
}

} // namespace derivean::simulation::test
