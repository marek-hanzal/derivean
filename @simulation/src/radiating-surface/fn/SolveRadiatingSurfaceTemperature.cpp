#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::radiatingSurface {

std::optional<double> solveRadiatingSurfaceTemperature(double availableTemperatureKelvin, double resistance, double emissivity) noexcept {
    if (!std::isfinite(availableTemperatureKelvin) || availableTemperatureKelvin < 0.0 ||
        !std::isfinite(resistance) || resistance < 0.0 || !std::isfinite(emissivity) || emissivity < 0.0) {
        return std::nullopt;
    }
    if (emissivity == 0.0 || resistance == 0.0) {
        return availableTemperatureKelvin;
    }
    double lowerTemperatureKelvin = 0.0;
    double upperTemperatureKelvin = availableTemperatureKelvin;
    // The boundary equation is strictly increasing on this interval. Bisection reaches the FP64 bracket.
    while (true) {
        const double temperatureKelvin = std::midpoint(lowerTemperatureKelvin, upperTemperatureKelvin);
        if (temperatureKelvin == lowerTemperatureKelvin || temperatureKelvin == upperTemperatureKelvin) {
            return temperatureKelvin;
        }
        const double flux = material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, temperatureKelvin, 0.0);
        if (temperatureKelvin + resistance * flux > availableTemperatureKelvin) {
            upperTemperatureKelvin = temperatureKelvin;
        } else {
            lowerTemperatureKelvin = temperatureKelvin;
        }
    }
}

} // namespace derivean::simulation::radiatingSurface
