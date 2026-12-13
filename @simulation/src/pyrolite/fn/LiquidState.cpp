#include "pyrolite/fn/LiquidState.hpp"

#include "interior/fn/MantleThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::pyrolite {
namespace {

using namespace interior;

// Bracket the compressed branch throughout the supported pressure and temperature range.
// The endpoints are numerical search bounds, never assigned to out-of-domain states.
constexpr double lowerDensity = 1550.;
constexpr double upperDensity = 6000.;

constexpr double maximumPressurePascals = 140.e9;

bool supportedTemperature(double temperature) noexcept {
    return temperature >= minimumLiquidTemperatureKelvin && temperature <= maximumLiquidTemperatureKelvin;
}

// A round trip through specific volume and energy perturbs log density by a few ulps.
// Use dP/dln(rho) to distinguish that error from genuine tension or overpressure.
double pressureRoundoff(const MeltProperties& properties) noexcept {
    return 32. * std::numeric_limits<double>::epsilon() * properties.isothermalBulkModulusPascals;
}

} // namespace

bool extrapolatedThermalPressure(double temperatureKelvin) noexcept {
    return temperatureKelvin < coolerMelt.temperatureKelvin || temperatureKelvin > hotterMelt.temperatureKelvin;
}

std::optional<double> meltDensityKilogramsPerCubicMeter(double pressurePascals, double temperatureKelvin,
                                                        double previousDensity) noexcept {
    if (!(pressurePascals >= 0. && pressurePascals <= maximumPressurePascals &&
          supportedTemperature(temperatureKelvin))) {
        return {};
    }
    double lower = lowerDensity;
    double upper = upperDensity;
    double density =
        previousDensity >= lower && previousDensity <= upper ? previousDensity : std::midpoint(lower, upper);
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        auto properties = evaluateMelt(density, temperatureKelvin);
        const double residual = properties.pressurePascals - pressurePascals;
        const double modulus = properties.isothermalBulkModulusPascals;
        if (!(std::isfinite(modulus) && std::isfinite(residual))) {
            return {};
        }
        if (modulus > 0. && std::abs(residual) <= .25 * pressureRoundoff(properties)) {
            return density;
        }
        if (residual < 0.) {
            lower = density;
        } else {
            upper = density;
        }
        // A trial on the dilute, unstable side has pressure below the
        // target. Bisect back toward compression before taking Newton steps.
        if (modulus <= 0.) {
            density = std::midpoint(lower, upper);
            continue;
        }
        const double candidate = density - density * residual / modulus;
        density = candidate > lower && candidate < upper ? candidate : std::midpoint(lower, upper);
    }
    return {};
}

} // namespace derivean::simulation::pyrolite
