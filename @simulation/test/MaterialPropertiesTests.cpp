#include "SimulationTestSupport.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runMaterialPropertiesTests() {
    int failures = 0;
    // Independent 1 nm sum of Planck radiance from 380 through 780 nm against CIE 018:2019,
    // Table 6, followed by the D65 linear sRGB matrix (docs/credits.md). Allow 0.5% per
    // channel for the analytic observer fit and 10 nm sampling at the solar probe.
    const auto solarColor = material::computeBlackbodyLinearRgb(5772.0);
    constexpr double relativeColorTolerance = 0.005;
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.redChannel, 3003197.78,
                          relativeColorTolerance * 3003197.78, "linear red");
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.greenChannel, 2633157.02,
                          relativeColorTolerance * 2633157.02, "linear green");
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.blueChannel, 2462915.42,
                          relativeColorTolerance * 2462915.42, "linear blue");

    // Integrating Planck's law gives sigma = 2*pi^5*k^4 / (15*h^3*c^2).
    // Independent SI defining constants (BIPM, docs/credits.md). The production
    // constant is rounded to ten significant digits, within 1e-10 relative.
    constexpr double boltzmannConstant = 1.380649e-23;
    constexpr double planckConstant = 6.62607015e-34;
    constexpr double lightSpeedMetersPerSecond = 299792458.0;
    const double radiationConstant =
        2.0 * std::pow(std::numbers::pi, 5) * std::pow(boltzmannConstant, 4) /
        (15.0 * std::pow(planckConstant, 3) * lightSpeedMetersPerSecond * lightSpeedMetersPerSecond);
    const double expectedCooling = 0.8 * radiationConstant * (std::pow(300.0, 4) - std::pow(200.0, 4));
    using material::computeRadiativeHeatFluxWattsPerSquareMeter;
    requireSimulationNear(failures, "Emissivity 0.8 at 300 K surrounded by 200 K",
                          computeRadiativeHeatFluxWattsPerSquareMeter(0.8, 300.0, 200.0), expectedCooling,
                          1.0e-10 * expectedCooling, "W/m²");
    requireSimulationNear(failures, "Emissivity 0.8 at 200 K surrounded by 300 K",
                          computeRadiativeHeatFluxWattsPerSquareMeter(0.8, 200.0, 300.0), -expectedCooling,
                          1.0e-10 * expectedCooling, "W/m²");
    requireSimulationCondition(failures,
                               computeRadiativeHeatFluxWattsPerSquareMeter(1.0, 300.0, 300.0) == 0.0 &&
                                   computeRadiativeHeatFluxWattsPerSquareMeter(0.0, 300.0, 200.0) == 0.0,
                               "Equal temperatures or zero emissivity give zero net flux");
    requireSimulationCondition(failures,
                               std::isnan(computeRadiativeHeatFluxWattsPerSquareMeter(1.1, 200.0, 300.0)) &&
                                   std::isnan(computeRadiativeHeatFluxWattsPerSquareMeter(1.0, -1.0, 300.0)) &&
                                   std::isnan(computeRadiativeHeatFluxWattsPerSquareMeter(
                                       1.0, 200.0, std::numeric_limits<double>::infinity())),
                               "Reject emissivity outside [0,1] and invalid temperatures");
    return failures;
}

} // namespace derivean::simulation::test
