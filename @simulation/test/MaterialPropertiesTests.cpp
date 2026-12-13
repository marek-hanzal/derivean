#include "SimulationTestSupport.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>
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
    requireSimulationNear(failures, "Solar effective temperature uses the Stefan-Boltzmann constant",
                          material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth, radiationConstant,
                          1.0e-10 * radiationConstant, "W/(m² K⁴)");
    return failures;
}

} // namespace derivean::simulation::test
