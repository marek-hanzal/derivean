#include "SimulationTestSupport.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

namespace {
void checkObserver(int& failures, double temperatureKelvin, material::LinearRgbColor reference) {
    const auto description = std::format("{} K vs 1 nm observer", temperatureKelvin);
    const auto result = material::blackbodyRadiance(temperatureKelvin);
    if (!result) {
        requireSimulationCondition(failures, false, std::format("{}: {}", description, result.error()).c_str());
        return;
    }
    // Allow 20 parts per million of the peak channel across the 800–6500 K probes.
    // The 5 nm quadrature error dominates. Near zero a relative channel test is ill-conditioned.
    const double tolerance = reference.redChannel * 2e-5;
    requireSimulationNear(failures, description.c_str(), result->redChannel, reference.redChannel, tolerance,
                          "linear red W/(m² sr)");
    requireSimulationNear(failures, description.c_str(), result->greenChannel, reference.greenChannel, tolerance,
                          "linear green W/(m² sr)");
    requireSimulationNear(failures, description.c_str(), result->blueChannel, reference.blueChannel, tolerance,
                          "linear blue W/(m² sr)");
}
} // namespace

int runMaterialPropertiesTests() {
    int failures = 0;
    // Independent 1 nm sum of Planck radiance from 380 through 780 nm against CIE 018:2019,
    // Table 6, followed by the D65 linear sRGB matrix (docs/credits.md). Allow 0.5% per
    // channel for compatibility with the earlier truncated spectral range and rounded matrix.
    const auto solarColor = material::computeBlackbodyLinearRgb(5772.0);
    constexpr double relativeColorTolerance = 0.005;
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.redChannel, 3003197.78,
                          relativeColorTolerance * 3003197.78, "linear red");
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.greenChannel, 2633157.02,
                          relativeColorTolerance * 2633157.02, "linear green");
    requireSimulationNear(failures, "5772 K vs tabulated CIE observer", solarColor.blueChannel, 2462915.42,
                          relativeColorTolerance * 2462915.42, "linear blue");

    const auto melt = material::computeBlackbodyLinearRgb(1811);
    requireSimulationNear(failures, "1811 K red, CIE table 6", melt.redChannel, 515.0617178236766,
                          515.0617178236766 * 2e-5, "W/(m² sr)");

    requireSimulationCondition(failures, melt.blueChannel == 0, "standalone display blue remains nonnegative");
    // Independent frequency-domain integral, material/BlackbodyReference.py, 360 through 830 nm.
    checkObserver(failures, 800, {6.40337339646e-5, -2.37579604303e-6, -9.73488352782e-7});
    checkObserver(failures, 1000, {0.0180955128015, 0.000157283982509, -0.000353660726273});
    checkObserver(failures, 1300, {3.51127776911, 0.290201902421, -0.0782347999272});
    checkObserver(failures, 1811, {515.061717824, 108.544666003, -3.16735905852});
    checkObserver(failures, 1900, {933.991197874, 217.202409438, -0.00502784508839});
    checkObserver(failures, 2000, {1711.10632232, 439.350610568, 13.9099583946});
    checkObserver(failures, 2400, {11614.7124186, 4063.941719, 618.651014678});
    checkObserver(failures, 2500, {17024.9546534, 6335.90804592, 1149.20226275});
    checkObserver(failures, 5772, {3003364.44573, 2632856.56587, 2463893.24588});
    checkObserver(failures, 6500, {4692923.88288, 4424878.57795, 4656163.58537});
    const auto cold = material::blackbodyRadiance(300);
    requireSimulationCondition(failures, cold && cold->redChannel > 0 && cold->redChannel < 2e-23,
                               "300 K retains extremely faint visible radiance below 2e-23 W/(m² sr)");
    using Limits = std::numeric_limits<double>;
    for (double temperature : {-1., 0., Limits::quiet_NaN(), Limits::infinity(), Limits::max(), Limits::min()}) {
        requireSimulationCondition(failures, !material::blackbodyRadiance(temperature),
                                   std::format("{} K must fail explicitly", temperature).c_str());
    }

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
