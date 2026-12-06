#include "material/fn/RadiativeTransfer.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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

double advanceEnthalpyRadiativeCooling(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept {
    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double emissivity = materialProperties.thermalEmissivity;
    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || volumetricHeatCapacity <= 0.0 || layerDepthMeters <= 0.0) {
        return std::max(initialSpecificEnthalpyEquivalentKelvin, spaceTemperatureKelvin);
    }

    const double latentTempEquivalent = computeLatentTemperatureEquivalentKelvin(materialProperties);
    if (latentTempEquivalent <= 0.0) {
        return advanceTemperatureRadiativeCooling(
            initialSpecificEnthalpyEquivalentKelvin,
            emissivity,
            volumetricHeatCapacity,
            layerDepthMeters,
            spaceTemperatureKelvin,
            deltaSeconds
        );
    }

    const double solidus = materialProperties.solidusTemperatureKelvin;
    const double liquidus = std::max(materialProperties.liquidusTemperatureKelvin, solidus);
    const double enthalpySolidus = solidus;
    const double enthalpyLiquidus = liquidus + latentTempEquivalent;
    const double baseCoolingRate =
        (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (volumetricHeatCapacity * layerDepthMeters);

    auto computeTimeToCoolBetween = [&](double startTemp, double targetTemp, double coolingRate) noexcept -> double {
        if (startTemp <= targetTemp || targetTemp <= spaceTemperatureKelvin || coolingRate <= 0.0) {
            return std::numeric_limits<double>::infinity();
        }
        const double ratio = spaceTemperatureKelvin / startTemp;
        const double ratioSquared = ratio * ratio;
        const double effectiveRate = coolingRate * std::max(0.0, 1.0 - ratioSquared * ratioSquared);
        if (effectiveRate <= 0.0) {
            return std::numeric_limits<double>::infinity();
        }
        const double startInvCubed = 1.0 / (startTemp * startTemp * startTemp);
        const double targetInvCubed = 1.0 / (targetTemp * targetTemp * targetTemp);
        return (targetInvCubed - startInvCubed) / (3.0 * effectiveRate);
    };

    double theta = std::max(initialSpecificEnthalpyEquivalentKelvin, spaceTemperatureKelvin);
    double remainingSeconds = deltaSeconds;

    // Regime 1: Fully molten above liquidus (theta > enthalpyLiquidus).
    if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
        const double temperature = theta - latentTempEquivalent;
        const double targetTemp = std::max(liquidus, spaceTemperatureKelvin);
        const double timeToLiquidus = computeTimeToCoolBetween(temperature, targetTemp, baseCoolingRate);
        if (remainingSeconds >= timeToLiquidus && targetTemp == liquidus) {
            theta = enthalpyLiquidus;
            remainingSeconds -= timeToLiquidus;
        } else {
            const double cooledTemp = advanceTemperatureRadiativeCooling(
                temperature, emissivity, volumetricHeatCapacity, layerDepthMeters, spaceTemperatureKelvin, remainingSeconds
            );
            theta = cooledTemp + latentTempEquivalent;
            remainingSeconds = 0.0;
        }
    }

    // Regime 2: Two-phase mush / latent-heat release (enthalpySolidus < theta <= enthalpyLiquidus).
    if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
        const double meltingInterval = liquidus - solidus;
        if (meltingInterval <= 1.0e-6) {
            // Pure substance isothermal freezing plateau (e.g. Water at 273.15 K).
            if (solidus > spaceTemperatureKelvin) {
                const double flux = computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
                const double thetaRate = flux / (volumetricHeatCapacity * layerDepthMeters);
                const double availableLatentTheta = theta - enthalpySolidus;
                const double timeToSolidus = (thetaRate > 0.0) ? (availableLatentTheta / thetaRate) : std::numeric_limits<double>::infinity();
                if (remainingSeconds >= timeToSolidus) {
                    theta = enthalpySolidus;
                    remainingSeconds -= timeToSolidus;
                } else {
                    theta -= thetaRate * remainingSeconds;
                    remainingSeconds = 0.0;
                }
            } else {
                remainingSeconds = 0.0;
            }
        } else {
            const double effectiveHeatCapacityScale = 1.0 + latentTempEquivalent / meltingInterval;
            const double meltFraction = (theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus);
            const double temperature = solidus + meltFraction * meltingInterval;
            const double targetTemp = std::max(solidus, spaceTemperatureKelvin);
            const double mushCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
            const double timeToSolidus = computeTimeToCoolBetween(temperature, targetTemp, mushCoolingRate);
            if (remainingSeconds >= timeToSolidus && targetTemp == solidus) {
                theta = enthalpySolidus;
                remainingSeconds -= timeToSolidus;
            } else {
                const double cooledTemp = advanceTemperatureRadiativeCooling(
                    temperature,
                    emissivity,
                    volumetricHeatCapacity * effectiveHeatCapacityScale,
                    layerDepthMeters,
                    spaceTemperatureKelvin,
                    remainingSeconds
                );
                const double updatedMeltFraction = std::clamp((cooledTemp - solidus) / meltingInterval, 0.0, 1.0);
                theta = cooledTemp + updatedMeltFraction * latentTempEquivalent;
                remainingSeconds = 0.0;
            }
        }
    }

    // Regime 3: Fully solid below solidus (theta <= enthalpySolidus).
    if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
        theta = advanceTemperatureRadiativeCooling(
            theta, emissivity, volumetricHeatCapacity, layerDepthMeters, spaceTemperatureKelvin, remainingSeconds
        );
    }

    return std::clamp(theta, spaceTemperatureKelvin, initialSpecificEnthalpyEquivalentKelvin);
}

} // namespace derivean::simulation::material
