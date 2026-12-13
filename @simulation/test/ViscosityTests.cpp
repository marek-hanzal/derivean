#include "SimulationTestSupport.hpp"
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
    return failures;
}

} // namespace derivean::simulation::test
