#include "material/fn/RadiativeTransfer.hpp"

#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::material {

double computeRadiativeHeatFluxWattsPerSquareMeter(
    double thermalEmissivity,
    double temperatureKelvin,
    double spaceTemperatureKelvin
) noexcept {
    if (thermalEmissivity <= 0.0) {
        return 0.0;
    }
    const double clampedTemperature = std::max(temperatureKelvin, spaceTemperatureKelvin);
    const double temperatureSquared = clampedTemperature * clampedTemperature;
    const double spaceSquared = spaceTemperatureKelvin * spaceTemperatureKelvin;
    return thermalEmissivity *
           stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           (temperatureSquared * temperatureSquared - spaceSquared * spaceSquared);
}

double advanceTemperatureRadiativeCooling(
    double initialTemperatureKelvin,
    double thermalEmissivity,
    double volumetricHeatCapacityJoulesPerCubicMeterKelvin,
    double layerDepthMeters,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept {
    if (deltaSeconds <= 0.0 ||
        thermalEmissivity <= 0.0 ||
        volumetricHeatCapacityJoulesPerCubicMeterKelvin <= 0.0 ||
        layerDepthMeters <= 0.0 ||
        initialTemperatureKelvin <= spaceTemperatureKelvin) {
        return std::max(initialTemperatureKelvin, spaceTemperatureKelvin);
    }

    const double coolingRateCoefficient =
        (thermalEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (volumetricHeatCapacityJoulesPerCubicMeterKelvin * layerDepthMeters);

    // Exact closed-form integral of dT/dt = -k * (T^4 - T_space^4):
    //   T(t + dt) = T_0 / cbrt(1 + 3 * k_effective * T_0^3 * dt)
    // where k_effective = k * (1 - (T_space / T_0)^4) matches the exact tangent derivative
    // at small dt, vanishes smoothly at equilibrium T_0 == T_space, and is semigroup-exact
    // (100x 1-day steps == 1x 100-day jump) whenever T >> T_space (Stefan 1879; Boltzmann 1884).
    const double backgroundRatio = spaceTemperatureKelvin / initialTemperatureKelvin;
    const double backgroundRatioSquared = backgroundRatio * backgroundRatio;
    const double effectiveCoolingRate =
        coolingRateCoefficient * std::max(0.0, 1.0 - backgroundRatioSquared * backgroundRatioSquared);
    const double initialCubed =
        initialTemperatureKelvin * initialTemperatureKelvin * initialTemperatureKelvin;
    const double denominatorCube = 1.0 + 3.0 * effectiveCoolingRate * initialCubed * deltaSeconds;
    const double cooledTemperature = initialTemperatureKelvin / std::cbrt(denominatorCube);
    return std::clamp(cooledTemperature, spaceTemperatureKelvin, initialTemperatureKelvin);
}

} // namespace derivean::simulation::material
