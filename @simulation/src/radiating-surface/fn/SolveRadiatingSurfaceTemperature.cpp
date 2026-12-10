#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

#include "material/constant/ThermodynamicConstants.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::radiatingSurface {

namespace {
// Keep the logarithms out of the ordinary Newton loop and its preheader.
[[gnu::noinline, gnu::cold, nodiscard]] double logarithmicRadiativeDrop(double resistance, double emissivity,
                                                                        double temperatureKelvin) noexcept {
    return std::exp(std::log(resistance) + std::log(emissivity) +
                    std::log(material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) +
                    4.0 * std::log(temperatureKelvin));
}
} // namespace

std::optional<double> solveRadiatingSurfaceTemperature(double availableTemperatureKelvin, double resistance,
                                                       double emissivity) noexcept {
    if (!std::isfinite(availableTemperatureKelvin) || availableTemperatureKelvin < 0.0 || !std::isfinite(resistance) ||
        resistance < 0.0 || !std::isfinite(emissivity) || emissivity < 0.0) {
        return std::nullopt;
    }
    if (emissivity == 0.0 || resistance == 0.0 || availableTemperatureKelvin == 0.0) {
        return availableTemperatureKelvin;
    }
    const double radiationCoefficient = emissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    double lowerTemperatureKelvin = 0.0;
    double upperTemperatureKelvin = availableTemperatureKelvin;
    double temperatureKelvin = upperTemperatureKelvin;
    // The strictly increasing boundary equation has one root in the physical bracket.
    while (true) {
        const double temperatureSquared = temperatureKelvin * temperatureKelvin;
        double radiativeDrop = resistance * (radiationCoefficient * (temperatureSquared * temperatureSquared));
        if (!std::isfinite(radiativeDrop) || radiativeDrop == 0.0) {
            // Recover products outside the normal exponent range without an intermediate overflow.
            radiativeDrop = logarithmicRadiativeDrop(resistance, emissivity, temperatureKelvin);
        }
        const double residual = temperatureKelvin + radiativeDrop - availableTemperatureKelvin;
        if (residual == 0.0) {
            return temperatureKelvin;
        }
        if (residual > 0.0) {
            upperTemperatureKelvin = temperatureKelvin;
        } else {
            lowerTemperatureKelvin = temperatureKelvin;
        }

        const double derivative = 1.0 + 4.0 * (radiativeDrop / temperatureKelvin);
        const double candidate = temperatureKelvin - residual / derivative;
        if (candidate == temperatureKelvin && std::isfinite(derivative)) {
            return temperatureKelvin;
        }
        if (candidate > lowerTemperatureKelvin && candidate < upperTemperatureKelvin) {
            temperatureKelvin = candidate;
        } else {
            temperatureKelvin = std::midpoint(lowerTemperatureKelvin, upperTemperatureKelvin);
            if (temperatureKelvin == lowerTemperatureKelvin || temperatureKelvin == upperTemperatureKelvin) {
                return temperatureKelvin;
            }
        }
    }
}

} // namespace derivean::simulation::radiatingSurface
