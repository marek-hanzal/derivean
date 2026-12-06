// Cohesive 3-regime analytical Stefan-Boltzmann + solar insolation radiative balance solver (288 lines).
#include "material/fn/RadiativeTransfer.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::material {

double computeSurfaceSolarAlbedo(const MaterialProperties& materialProperties) noexcept {
    const std::uint32_t hex = materialProperties.drySurfaceColorHex;
    const double linearRed = std::pow(static_cast<double>((hex >> 16U) & 0xFFU) / 255.0, 2.2);
    const double linearGreen = std::pow(static_cast<double>((hex >> 8U) & 0xFFU) / 255.0, 2.2);
    const double linearBlue = std::pow(static_cast<double>(hex & 0xFFU) / 255.0, 2.2);
    return std::clamp(0.2126 * linearRed + 0.7152 * linearGreen + 0.0722 * linearBlue, 0.0, 0.95);
}

namespace {

// Exact analytical antiderivative Psi(u) = 1/4 ln|(1+u)/(1-u)| + 1/2 atan(u) of dT/dt = k * (T_eq^4 - T^4)
// where u = T / T_eq. Strictly monotonic in both cooling (u > 1) and warming (u < 1) regimes.
double evaluateRadiativeBalanceAntiderivative(double normalizedTemperature) noexcept {
    const double u = std::max(normalizedTemperature, 0.0);
    const double distanceFromUnity = std::max(std::abs(1.0 - u), 1.0e-15);
    return 0.25 * std::log((1.0 + u) / distanceFromUnity) + 0.5 * std::atan(u);
}

double solveSinglePhaseRadiativeBalance(
    double startTemp,
    double equilibriumTemp,
    double rateCoefficient,
    double deltaSeconds
) noexcept {
    if (deltaSeconds <= 0.0 || rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return startTemp;
    }
    if (std::abs(startTemp - equilibriumTemp) <= 1.0e-12 * std::max(equilibriumTemp, 1.0)) {
        return equilibriumTemp;
    }

    const double t0 = std::max(startTemp, 1.0e-6);
    const double teq = equilibriumTemp;
    const double t0Sq = t0 * t0;
    const double teqSq = teq * teq;
    const double initialRate = rateCoefficient * (teqSq * teqSq - t0Sq * t0Sq);
    const double linearizedDelta = std::abs(initialRate * deltaSeconds);
    const double stiffness = 4.0 * rateCoefficient * t0 * t0 * t0 * deltaSeconds;
    if (linearizedDelta < 1.0e-4 * std::max(t0, teq) && stiffness < 1.0e-3) {
        const double taylorTemp = t0 + initialRate * deltaSeconds * (1.0 - 0.5 * stiffness);
        return (t0 > teq) ? std::clamp(taylorTemp, teq, t0) : std::clamp(taylorTemp, t0, teq);
    }

    const double u0 = t0 / teq;
    const double tau = rateCoefficient * teq * teq * teq * deltaSeconds;
    const double targetPsi = evaluateRadiativeBalanceAntiderivative(u0) + tau;
    if (targetPsi > 18.0) {
        return teq;
    }

    const bool isCooling = (u0 > 1.0);
    double low = isCooling ? (1.0 + 1.0e-12) : u0;
    double high = isCooling ? u0 : (1.0 - 1.0e-12);
    double u = 0.5 * (low + high);
    for (int iteration = 0; iteration < 16; ++iteration) {
        const double psiValue = evaluateRadiativeBalanceAntiderivative(u);
        const double residual = psiValue - targetPsi;
        if (std::abs(residual) < 1.0e-13) {
            break;
        }
        const double uSq = u * u;
        if (isCooling) {
            if (residual > 0.0) {
                low = u;
            } else {
                high = u;
            }
            const double newtonCandidate = u + residual * (uSq * uSq - 1.0);
            u = (newtonCandidate > low && newtonCandidate < high) ? newtonCandidate : (0.5 * (low + high));
        } else {
            if (residual < 0.0) {
                low = u;
            } else {
                high = u;
            }
            const double newtonCandidate = u - residual * (1.0 - uSq * uSq);
            u = (newtonCandidate > low && newtonCandidate < high) ? newtonCandidate : (0.5 * (low + high));
        }
    }
    const double resultTemp = u * teq;
    return isCooling ? std::clamp(resultTemp, teq, t0) : std::clamp(resultTemp, t0, teq);
}

double computeTimeToReachTemperature(
    double startTemp,
    double targetTemp,
    double equilibriumTemp,
    double rateCoefficient
) noexcept {
    if (rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    const bool validCooling = (startTemp > targetTemp && targetTemp > equilibriumTemp);
    const bool validWarming = (startTemp < targetTemp && targetTemp < equilibriumTemp);
    if (!validCooling && !validWarming) {
        return std::numeric_limits<double>::infinity();
    }
    const double deltaPsi =
        evaluateRadiativeBalanceAntiderivative(targetTemp / equilibriumTemp) -
        evaluateRadiativeBalanceAntiderivative(startTemp / equilibriumTemp);
    return (deltaPsi > 0.0) ? (deltaPsi / (rateCoefficient * equilibriumTemp * equilibriumTemp * equilibriumTemp))
                            : std::numeric_limits<double>::infinity();
}

} // namespace

NetRadiativeBalanceResult advanceEnthalpyNetRadiativeBalance(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double absorbedSolarFluxWattsPerSquareMeter,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept {
    NetRadiativeBalanceResult result{};
    result.updatedSpecificEnthalpyEquivalentKelvin = initialSpecificEnthalpyEquivalentKelvin;

    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double emissivity = materialProperties.thermalEmissivity;
    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || volumetricHeatCapacity <= 0.0 || layerDepthMeters <= 0.0) {
        return result;
    }

    const double solarFlux = std::max(0.0, absorbedSolarFluxWattsPerSquareMeter);
    if (solarFlux <= 0.0) {
        const double cooled = advanceEnthalpyRadiativeCooling(
            initialSpecificEnthalpyEquivalentKelvin,
            materialProperties,
            layerDepthMeters,
            spaceTemperatureKelvin,
            deltaSeconds
        );
        result.updatedSpecificEnthalpyEquivalentKelvin = cooled;
        result.absorbedSolarEnthalpyEquivalentKelvin = 0.0;
        result.radiatedEnthalpyEquivalentKelvin = std::max(0.0, initialSpecificEnthalpyEquivalentKelvin - cooled);
        return result;
    }

    const double absorbedSolarTheta = (solarFlux / (volumetricHeatCapacity * layerDepthMeters)) * deltaSeconds;
    const double spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const double equilibriumTemp = std::pow(
        spaceSq * spaceSq + solarFlux / (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
        0.25
    );
    const double baseRate =
        (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (volumetricHeatCapacity * layerDepthMeters);
    const double latentTemp = computeLatentTemperatureEquivalentKelvin(materialProperties);

    double theta = std::max(initialSpecificEnthalpyEquivalentKelvin, spaceTemperatureKelvin);
    double remainingSeconds = deltaSeconds;

    if (latentTemp <= 0.0) {
        theta = solveSinglePhaseRadiativeBalance(theta, equilibriumTemp, baseRate, remainingSeconds);
    } else {
        const double solidus = materialProperties.solidusTemperatureKelvin;
        const double liquidus = std::max(materialProperties.liquidusTemperatureKelvin, solidus);
        const double enthalpySolidus = solidus;
        const double enthalpyLiquidus = liquidus + latentTemp;
        const double meltingInterval = liquidus - solidus;

        const double startTemp = (theta <= enthalpySolidus)
            ? theta
            : ((theta >= enthalpyLiquidus)
                   ? (theta - latentTemp)
                   : (solidus + ((theta - enthalpySolidus) / std::max(enthalpyLiquidus - enthalpySolidus, 1.0e-9)) * meltingInterval));

        if (startTemp > equilibriumTemp) {
            // Cooling: Liquid -> Mush -> Solid toward equilibriumTemp.
            if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
                const double temp = theta - latentTemp;
                const double timeToLiq = computeTimeToReachTemperature(temp, liquidus, equilibriumTemp, baseRate);
                if (remainingSeconds >= timeToLiq) {
                    theta = enthalpyLiquidus;
                    remainingSeconds -= timeToLiq;
                } else {
                    theta = solveSinglePhaseRadiativeBalance(temp, equilibriumTemp, baseRate, remainingSeconds) + latentTemp;
                    remainingSeconds = 0.0;
                }
            }
            if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-6) {
                    const double netFluxOut =
                        computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin) - solarFlux;
                    if (netFluxOut > 0.0) {
                        const double thetaRate = netFluxOut / (volumetricHeatCapacity * layerDepthMeters);
                        const double timeToSol = (theta - enthalpySolidus) / thetaRate;
                        if (remainingSeconds >= timeToSol) {
                            theta = enthalpySolidus;
                            remainingSeconds -= timeToSol;
                        } else {
                            theta -= thetaRate * remainingSeconds;
                            remainingSeconds = 0.0;
                        }
                    } else {
                        remainingSeconds = 0.0;
                    }
                } else {
                    const double effScale = 1.0 + latentTemp / meltingInterval;
                    const double temp = solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const double timeToSol = computeTimeToReachTemperature(temp, solidus, equilibriumTemp, baseRate / effScale);
                    if (remainingSeconds >= timeToSol) {
                        theta = enthalpySolidus;
                        remainingSeconds -= timeToSol;
                    } else {
                        const double newTemp = solveSinglePhaseRadiativeBalance(temp, equilibriumTemp, baseRate / effScale, remainingSeconds);
                        const double meltFrac = std::clamp((newTemp - solidus) / meltingInterval, 0.0, 1.0);
                        theta = newTemp + meltFrac * latentTemp;
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
                theta = solveSinglePhaseRadiativeBalance(theta, equilibriumTemp, baseRate, remainingSeconds);
            }
        } else if (startTemp < equilibriumTemp) {
            // Warming / Melting: Solid -> Mush -> Liquid toward equilibriumTemp.
            if (theta < enthalpySolidus && remainingSeconds > 0.0) {
                const double timeToSol = computeTimeToReachTemperature(theta, solidus, equilibriumTemp, baseRate);
                if (remainingSeconds >= timeToSol) {
                    theta = enthalpySolidus;
                    remainingSeconds -= timeToSol;
                } else {
                    theta = solveSinglePhaseRadiativeBalance(theta, equilibriumTemp, baseRate, remainingSeconds);
                    remainingSeconds = 0.0;
                }
            }
            if (theta >= enthalpySolidus && theta < enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-6) {
                    const double netFluxIn =
                        solarFlux - computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
                    if (netFluxIn > 0.0) {
                        const double thetaRate = netFluxIn / (volumetricHeatCapacity * layerDepthMeters);
                        const double timeToLiq = (enthalpyLiquidus - theta) / thetaRate;
                        if (remainingSeconds >= timeToLiq) {
                            theta = enthalpyLiquidus;
                            remainingSeconds -= timeToLiq;
                        } else {
                            theta += thetaRate * remainingSeconds;
                            remainingSeconds = 0.0;
                        }
                    } else {
                        remainingSeconds = 0.0;
                    }
                } else {
                    const double effScale = 1.0 + latentTemp / meltingInterval;
                    const double temp = solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const double timeToLiq = computeTimeToReachTemperature(temp, liquidus, equilibriumTemp, baseRate / effScale);
                    if (remainingSeconds >= timeToLiq) {
                        theta = enthalpyLiquidus;
                        remainingSeconds -= timeToLiq;
                    } else {
                        const double newTemp = solveSinglePhaseRadiativeBalance(temp, equilibriumTemp, baseRate / effScale, remainingSeconds);
                        const double meltFrac = std::clamp((newTemp - solidus) / meltingInterval, 0.0, 1.0);
                        theta = newTemp + meltFrac * latentTemp;
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta >= enthalpyLiquidus && remainingSeconds > 0.0) {
                const double temp = theta - latentTemp;
                theta = solveSinglePhaseRadiativeBalance(temp, equilibriumTemp, baseRate, remainingSeconds) + latentTemp;
            }
        }
    }

    result.updatedSpecificEnthalpyEquivalentKelvin = theta;
    result.absorbedSolarEnthalpyEquivalentKelvin = absorbedSolarTheta;
    result.radiatedEnthalpyEquivalentKelvin =
        absorbedSolarTheta - (theta - initialSpecificEnthalpyEquivalentKelvin);
    return result;
}

} // namespace derivean::simulation::material
