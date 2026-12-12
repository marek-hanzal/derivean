#include "SimulationTestSupport.hpp"
#include "convection/fn/FaceTransport.hpp"
#include "convection/fn/MixingLength.hpp"
#include "magma/fn/ReferenceSilicate.hpp"

#include <cmath>

namespace derivean::simulation::test {

int runConvectionTests() {
    using namespace convection;
    int failures = 0;
    // Independent mid-mantle molecular dynamics result, Karki & Stixrude, Fig. 3.
    requireSimulationNear(failures, "Liquid MgSiO3 at 70 GPa and 4000 K", std::exp(liquidLogViscosity(70.0e9, 4000.0)),
                          0.048, 0.010, "Pa s");
    requireSimulationNear(failures, "Geometric mean at critical melt fraction",
                          dynamicViscosityPascalSeconds(0.4, std::log(0.1)), 1.0e10, 0.001, "Pa s");
    // length 2 m and kinematic viscosity 1 m²/s give a crossover at (9/8)*18/16.
    for (double driving : {-1.0, 0.0}) {
        requireSimulationCondition(failures, mixingSpeedMetersPerSecond(driving, 2.0, 1.0) == 0.0,
                                   "No overturn in stable or neutral layers");
    }
    requireSimulationNear(failures, "Stokes limit", mixingSpeedMetersPerSecond(0.5625, 2.0, 1.0), 0.25, 1e-14, "m/s");
    requireSimulationNear(failures, "Equal speeds at crossover", mixingSpeedMetersPerSecond(81.0 / 64, 2.0, 1.0),
                          0.5625, 1e-14, "m/s");
    requireSimulationNear(failures, "Inertial limit", mixingSpeedMetersPerSecond(4.0, 2.0, 1.0), 1.0, 1e-14, "m/s");

    // Two representable steps in energy cannot resolve the sign of the
    // displaced temperature difference after compression and phase inversion.
    const ExchangeFace face{{1800, 2200}, 0, 3200, 1, 3000, 1e-7, 1000, 1000};
    const double hot = magma::referenceEnthalpyJoulesPerKilogram(3200);
    const double nearNeutral = std::nextafter(std::nextafter(hot, 2 * hot), 2 * hot);
    requireSimulationCondition(failures,
                               exchangePerSquareMeterPerSecond(face, 3200, hot, nearNeutral) == 0 &&
                                   exchangePerSquareMeterPerSecond(face, 3200, hot, hot + 1e-5) > 0,
                               "Unresolved roundoff at neutral stratification cannot mix tracers");

    return failures;
}

} // namespace derivean::simulation::test
