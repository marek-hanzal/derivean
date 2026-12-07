// Cohesive cancellation-free 3-regime analytical Stefan-Boltzmann + solar insolation + phase-coupled ice-albedo balance solver (484 lines).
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

// Shifted cooling antiderivative Psi_cool(u) = Psi(u) - pi/4 = 1/4 ln((u+1)/(u-1)) - 1/2 atan(1/u) for u > 1.
// Uses the exact odd-4k+3 power series in x = 1/u for u >= 2 to eliminate cancellation against pi/4 at large u (#109).
double evaluateCoolingRadiativeAntiderivative(double normalizedTemperature) noexcept {
    const double u = std::max(normalizedTemperature, 1.0 + 1.0e-15);
    if (u >= 2.0) {
        const double x = 1.0 / u;
        const double x2 = x * x;
        const double x4 = x2 * x2;
        return (x * x2) * (
            (1.0 / 3.0) +
            x4 * ((1.0 / 7.0) +
                  x4 * ((1.0 / 11.0) +
                        x4 * ((1.0 / 15.0) +
                              x4 * ((1.0 / 19.0) +
                                    x4 * ((1.0 / 23.0) + x4 * ((1.0 / 27.0) + x4 * (1.0 / 31.0)))))))
        );
    }
    const double distanceFromUnity = std::max(u - 1.0, 1.0e-15);
    return 0.25 * std::log((u + 1.0) / distanceFromUnity) - 0.5 * std::atan(1.0 / u);
}

// Warming antiderivative Psi_warm(u) = 1/4 ln((1+u)/(1-u)) + 1/2 atan(u) for u in [0, 1).
double evaluateWarmingRadiativeAntiderivative(double normalizedTemperature) noexcept {
    const double u = std::clamp(normalizedTemperature, 0.0, 1.0 - 1.0e-15);
    const double distanceFromUnity = std::max(1.0 - u, 1.0e-15);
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
    const bool isCooling = (u0 > 1.0);
    const double tau = rateCoefficient * teq * teq * teq * deltaSeconds;
    const double startPsi = isCooling
        ? evaluateCoolingRadiativeAntiderivative(u0)
        : evaluateWarmingRadiativeAntiderivative(u0);
    const double targetPsi = startPsi + tau;
    if (targetPsi > 18.0) {
        return teq;
    }

    double low = isCooling ? (1.0 + 1.0e-12) : u0;
    double high = isCooling ? u0 : (1.0 - 1.0e-12);
    double u = 0.5 * (low + high);
    if (isCooling) {
        const double uAsym = std::pow(1.0 / (u0 * u0 * u0) + 3.0 * tau, -1.0 / 3.0);
        if (uAsym > low && uAsym < high) {
            u = uAsym;
        } else if (targetPsi > 1.0) {
            const double uExp = 1.0 + 2.0 * std::exp(-4.0 * targetPsi);
            if (uExp > low && uExp < high) {
                u = uExp;
            }
        }
    }
    const double residualTolerance = 1.0e-13 * std::max(targetPsi, 1.0e-300);
    for (int iteration = 0; iteration < 16; ++iteration) {
        const double psiValue = isCooling
            ? evaluateCoolingRadiativeAntiderivative(u)
            : evaluateWarmingRadiativeAntiderivative(u);
        const double residual = psiValue - targetPsi;
        if (std::abs(residual) <= residualTolerance || (high - low) <= 1.0e-13 * std::max(u, 1.0)) {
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
    const double deltaPsi = validCooling
        ? (evaluateCoolingRadiativeAntiderivative(targetTemp / equilibriumTemp) -
           evaluateCoolingRadiativeAntiderivative(startTemp / equilibriumTemp))
        : (evaluateWarmingRadiativeAntiderivative(targetTemp / equilibriumTemp) -
           evaluateWarmingRadiativeAntiderivative(startTemp / equilibriumTemp));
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

NetRadiativeBalanceResult advanceEnthalpyPhaseCoupledRadiativeBalance(
    double initialSpecificEnthalpyEquivalentKelvin,
    const MaterialProperties& materialProperties,
    double layerDepthMeters,
    double incidentSolarFluxWattsPerSquareMeter,
    double liquidSurfaceAlbedo,
    double solidSurfaceAlbedo,
    double spaceTemperatureKelvin,
    double deltaSeconds
) noexcept {
    const double incidentFlux = std::max(0.0, incidentSolarFluxWattsPerSquareMeter);
    const double latentTemp = computeLatentTemperatureEquivalentKelvin(materialProperties);
    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double emissivity = materialProperties.thermalEmissivity;

    const double solidus = materialProperties.solidusTemperatureKelvin;
    const double liquidus = std::max(materialProperties.liquidusTemperatureKelvin, solidus);
    const double enthalpySolidus = solidus;
    const double enthalpyLiquidus = liquidus + latentTemp;
    const double lockupMeltFraction = 1.0 - rheologicalLockupSolidFraction;
    const double enthalpyLockup = enthalpySolidus + lockupMeltFraction * (enthalpyLiquidus - enthalpySolidus);
    const double lockupTemperature = solidus + lockupMeltFraction * (liquidus - solidus);

    const bool startsLocked = (latentTemp > 0.0) && (initialSpecificEnthalpyEquivalentKelvin <= enthalpyLockup);
    const double startingAlbedo = startsLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo;
    const double flux1 = std::clamp(1.0 - startingAlbedo, 0.0, 1.0) * incidentFlux;

    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || volumetricHeatCapacity <= 0.0 || layerDepthMeters <= 0.0 ||
        latentTemp <= 0.0 || incidentFlux <= 0.0 || std::abs(liquidSurfaceAlbedo - solidSurfaceAlbedo) <= 1.0e-6) {
        return advanceEnthalpyNetRadiativeBalance(
            initialSpecificEnthalpyEquivalentKelvin,
            materialProperties,
            layerDepthMeters,
            flux1,
            spaceTemperatureKelvin,
            deltaSeconds
        );
    }

    const double baseRate =
        (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (volumetricHeatCapacity * layerDepthMeters);
    const double spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const double teq1 = std::pow(
        spaceSq * spaceSq + flux1 / (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
        0.25
    );
    const double meltingInterval = liquidus - solidus;
    const double theta0 = std::max(initialSpecificEnthalpyEquivalentKelvin, spaceTemperatureKelvin);

    // Compute exact analytical crossing time tCross to reach enthalpyLockup under flux1.
    double timeToLockup = std::numeric_limits<double>::infinity();
    if (!startsLocked && theta0 > enthalpyLockup) {
        if (meltingInterval <= 1.0e-6) {
            const double netOut =
                computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin) - flux1;
            if (netOut > 0.0) {
                double tLiq = 0.0;
                if (theta0 > enthalpyLiquidus) {
                    tLiq = computeTimeToReachTemperature(theta0 - latentTemp, liquidus, teq1, baseRate);
                }
                const double thetaMushStart = std::min(theta0, enthalpyLiquidus);
                const double tMush = (thetaMushStart - enthalpyLockup) / (netOut / (volumetricHeatCapacity * layerDepthMeters));
                timeToLockup = tLiq + tMush;
            }
        } else if (teq1 < lockupTemperature) {
            double tLiq = 0.0;
            if (theta0 > enthalpyLiquidus) {
                tLiq = computeTimeToReachTemperature(theta0 - latentTemp, liquidus, teq1, baseRate);
            }
            const double effScale = 1.0 + latentTemp / meltingInterval;
            const double mushTemp = (theta0 >= enthalpyLiquidus)
                ? liquidus
                : (solidus + ((theta0 - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval);
            const double tMush = computeTimeToReachTemperature(mushTemp, lockupTemperature, teq1, baseRate / effScale);
            timeToLockup = tLiq + tMush;
        }
    } else if (startsLocked && theta0 <= enthalpyLockup) {
        if (meltingInterval <= 1.0e-6) {
            const double netIn =
                flux1 - computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
            if (netIn > 0.0) {
                double tSol = 0.0;
                if (theta0 < enthalpySolidus) {
                    tSol = computeTimeToReachTemperature(theta0, solidus, teq1, baseRate);
                }
                const double thetaMushStart = std::max(theta0, enthalpySolidus);
                const double tMush = (theta0 >= enthalpyLockup)
                    ? 0.0
                    : ((enthalpyLockup - thetaMushStart) / (netIn / (volumetricHeatCapacity * layerDepthMeters)));
                timeToLockup = tSol + tMush;
            }
        } else if (teq1 > lockupTemperature) {
            double tSol = 0.0;
            if (theta0 < enthalpySolidus) {
                tSol = computeTimeToReachTemperature(theta0, solidus, teq1, baseRate);
            }
            const double effScale = 1.0 + latentTemp / meltingInterval;
            const double mushTemp = (theta0 <= enthalpySolidus)
                ? solidus
                : (solidus + ((theta0 - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval);
            const double tMush = (theta0 >= enthalpyLockup || mushTemp >= lockupTemperature)
                ? 0.0
                : computeTimeToReachTemperature(mushTemp, lockupTemperature, teq1, baseRate / effScale);
            timeToLockup = tSol + tMush;
        }
    }

    if (!std::isfinite(timeToLockup) || timeToLockup >= deltaSeconds) {
        return advanceEnthalpyNetRadiativeBalance(
            initialSpecificEnthalpyEquivalentKelvin,
            materialProperties,
            layerDepthMeters,
            flux1,
            spaceTemperatureKelvin,
            deltaSeconds
        );
    }

    const double clampedCross = std::clamp(timeToLockup, 0.0, deltaSeconds);
    const double absorbed1 = (flux1 / (volumetricHeatCapacity * layerDepthMeters)) * clampedCross;
    const double radiated1 = absorbed1 - (enthalpyLockup - initialSpecificEnthalpyEquivalentKelvin);

    const double remainingSeconds = deltaSeconds - clampedCross;
    const double switchedAlbedo = startsLocked ? liquidSurfaceAlbedo : solidSurfaceAlbedo;
    const double flux2 = std::clamp(1.0 - switchedAlbedo, 0.0, 1.0) * incidentFlux;
    const double lockupOutgoingFlux =
        computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, lockupTemperature, spaceTemperatureKelvin);
    const bool continuesPastLockup =
        (!startsLocked && flux2 < lockupOutgoingFlux) || (startsLocked && flux2 > lockupOutgoingFlux);

    if (continuesPastLockup && remainingSeconds > 0.0) {
        const NetRadiativeBalanceResult part2 = advanceEnthalpyNetRadiativeBalance(
            enthalpyLockup,
            materialProperties,
            layerDepthMeters,
            flux2,
            spaceTemperatureKelvin,
            remainingSeconds
        );
        return NetRadiativeBalanceResult{
            part2.updatedSpecificEnthalpyEquivalentKelvin,
            absorbed1 + part2.absorbedSolarEnthalpyEquivalentKelvin,
            radiated1 + part2.radiatedEnthalpyEquivalentKelvin,
        };
    }

    const double equilibriumThetaFlux = (lockupOutgoingFlux / (volumetricHeatCapacity * layerDepthMeters)) * remainingSeconds;
    return NetRadiativeBalanceResult{
        enthalpyLockup,
        absorbed1 + equilibriumThetaFlux,
        radiated1 + equilibriumThetaFlux,
    };
}

} // namespace derivean::simulation::material
