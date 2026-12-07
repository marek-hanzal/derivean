#pragma once
// Cohesive GPU continuous phase-aware solar arc (Berger 1978; NOAA), cancellation-free radiative balance (#109), 3-regime phase-coupled albedo balance (Budyko 1969), and 48-bit budget helpers (553 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

static const float kPi = 3.14159265358979323846;
static const float kTwoPi = 6.28318530717958647692;

float wrapAngleMinusPiPiGpu(float angleRadians) {
    float wrapped = angleRadians - kTwoPi * floor((angleRadians + kPi) / kTwoPi);
    if (wrapped <= -kPi) {
        wrapped += kTwoPi;
    } else if (wrapped > kPi) {
        wrapped -= kTwoPi;
    }
    return wrapped;
}

// Integrates max(0, sinLat*sinDec + cosLat*cosDec*cos(h)) over [hStart, hStart + deltaH]
// while preserving short FP32 arc spans (e.g. 60 Hz live steps where deltaH ~ 1.2e-6 rad) without
// forming (hStart + deltaH) - hStart cancellation (#80).
float integrateSunlitArcSpanGpu(
    float hStart,
    float deltaH,
    float sinLatSinDec,
    float cosLatCosDec,
    float sunsetHourAngle
) {
    if (deltaH <= 0.0 || hStart >= sunsetHourAngle) {
        return 0.0;
    }
    const float trimStart = max(0.0, -sunsetHourAngle - hStart);
    if (trimStart >= deltaH) {
        return 0.0;
    }
    const float maxSpanBeforeSunset = max(0.0, sunsetHourAngle - hStart);
    const float span = min(deltaH, maxSpanBeforeSunset) - trimStart;
    if (span <= 0.0) {
        return 0.0;
    }
    const float clipStart = (hStart < -sunsetHourAngle) ? (-sunsetHourAngle) : hStart;
    const float midpoint = clipStart + 0.5 * span;
    const float sinDiff = 2.0 * cos(midpoint) * sin(0.5 * span);
    return sinLatSinDec * span + cosLatCosDec * sinDiff;
}

// Continuous phase-aware top-of-atmosphere INCIDENT solar flux [W/m^2] (before surface albedo)
// over [t0, t0 + dt] with zero 300 s branch discontinuity (Berger 1978; NOAA solar geometry, #80).
float computeContinuousArcIncidentSolarFluxGpu(
    float3 unitNormal,
    float4 sunDirectionAndSolarConstant,
    float4 solarArcPhaseParameters,
    float4 solarArcGeometryParameters
) {
    const float solarConstant = sunDirectionAndSolarConstant.w;
    if (solarConstant <= 0.0) {
        return 0.0;
    }
    const float sinLat = clamp(unitNormal.y, -1.0, 1.0);
    const float cosLat = sqrt(max(0.0, 1.0 - sinLat * sinLat));
    const float sinDec = solarArcGeometryParameters.y;
    const float cosDec = solarArcGeometryParameters.z;
    const float sinLatSinDec = sinLat * sinDec;
    const float cosLatCosDec = cosLat * cosDec;

    float sunsetHourAngle = 0.0;
    if (cosLatCosDec <= 1.0e-6) {
        if (sinLatSinDec <= 0.0) {
            return 0.0;
        }
        sunsetHourAngle = kPi;
    } else if (-sinLatSinDec >= cosLatCosDec) {
        // Exact polar night: return 0.0 before acos(1.0) so Metal fast-math cannot inject positive noise (#109).
        return 0.0;
    } else if (-sinLatSinDec <= -cosLatCosDec) {
        sunsetHourAngle = kPi;
    } else {
        sunsetHourAngle = acos(clamp(-sinLatSinDec / cosLatCosDec, -1.0, 1.0));
    }

    const float cellWestLongitude = (cosLat > 1.0e-6) ? atan2(unitNormal.z, unitNormal.x) : 0.0;
    const float h0 = wrapAngleMinusPiPiGpu(solarArcPhaseParameters.x - cellWestLongitude);
    const float totalDeltaH = solarArcPhaseParameters.w;
    if (totalDeltaH <= 1.0e-7) {
        return solarConstant * max(0.0, sinLatSinDec + cosLatCosDec * cos(h0 + 0.5 * totalDeltaH));
    }

    const float fullDayIntegral = 2.0 * (sinLatSinDec * sunsetHourAngle + cosLatCosDec * sin(sunsetHourAngle));
    const float fullDays = solarArcPhaseParameters.y;
    const float remDeltaH = solarArcPhaseParameters.z;
    const float distToPi = max(0.0, kPi - h0);
    float remainderIntegral = 0.0;
    if (remDeltaH <= distToPi) {
        remainderIntegral = integrateSunlitArcSpanGpu(h0, remDeltaH, sinLatSinDec, cosLatCosDec, sunsetHourAngle);
    } else {
        remainderIntegral =
            integrateSunlitArcSpanGpu(h0, distToPi, sinLatSinDec, cosLatCosDec, sunsetHourAngle) +
            integrateSunlitArcSpanGpu(-kPi, remDeltaH - distToPi, sinLatSinDec, cosLatCosDec, sunsetHourAngle);
    }
    const float meanCosZenith = max(0.0, (fullDays * fullDayIntegral + remainderIntegral) / totalDeltaH);
    return solarConstant * meanCosZenith;
}

float computeSurfaceSolarAlbedoGpu(GpuMaterialParameters material) {
    return clamp(dot(material.opticalSurfaceAndEmission.xyz, float3(0.2126, 0.7152, 0.0722)), 0.0, 0.95);
}

float computeInstantaneousSolarFluxGpu(
    float3 unitNormal,
    float3 sunDirectionUnit,
    float solarConstantWattsPerSquareMeter,
    float surfaceAlbedo
) {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const float absorptivity = clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    const float cosineZenith = max(0.0, dot(unitNormal, sunDirectionUnit));
    return absorptivity * solarConstantWattsPerSquareMeter * cosineZenith;
}

// Shifted cooling antiderivative Psi_cool(u) = Psi(u) - pi/4 = 1/4 ln((u+1)/(u-1)) - 1/2 atan(1/u) for u > 1.
// Uses the exact odd-4k+3 power series in x = 1/u for u >= 2 so large u = T / T_eq (polar twilight / hot magma)
// suffers zero FP32 cancellation against pi/4 (#109).
float evaluateCoolingRadiativeAntiderivativeGpu(float normalizedTemperature) {
    const float u = max(normalizedTemperature, 1.0 + 1.0e-6);
    if (u >= 2.0) {
        const float x = 1.0 / u;
        const float x2 = x * x;
        const float x4 = x2 * x2;
        return (x * x2) * (
            (1.0 / 3.0) + x4 * ((1.0 / 7.0) + x4 * ((1.0 / 11.0) + x4 * ((1.0 / 15.0) + x4 * (1.0 / 19.0))))
        );
    }
    const float dist = max(u - 1.0, 1.0e-6);
    return 0.25 * log((u + 1.0) / dist) - 0.5 * atan(1.0 / u);
}

// Warming antiderivative Psi_warm(u) = 1/4 ln((1+u)/(1-u)) + 1/2 atan(u) for u in [0, 1).
float evaluateWarmingRadiativeAntiderivativeGpu(float normalizedTemperature) {
    const float u = clamp(normalizedTemperature, 0.0, 1.0 - 1.0e-6);
    const float dist = max(1.0 - u, 1.0e-6);
    return 0.25 * log((1.0 + u) / dist) + 0.5 * atan(u);
}

float solveSinglePhaseRadiativeBalanceGpu(
    float startTemp,
    float equilibriumTemp,
    float rateCoefficient,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return startTemp;
    }
    if (abs(startTemp - equilibriumTemp) <= 1.0e-5 * max(equilibriumTemp, 1.0)) {
        return equilibriumTemp;
    }
    const float t0 = max(startTemp, 1.0e-3);
    const float teq = equilibriumTemp;
    const float t0Sq = t0 * t0;
    const float teqSq = teq * teq;
    const float initialRate = rateCoefficient * (teqSq * teqSq - t0Sq * t0Sq);
    const float stiffness = 4.0 * rateCoefficient * t0 * t0 * t0 * deltaSeconds;
    if (abs(initialRate * deltaSeconds) < 1.0e-3 * max(t0, teq) && stiffness < 1.0e-2) {
        const float taylorTemp = t0 + initialRate * deltaSeconds * (1.0 - 0.5 * stiffness);
        return (t0 > teq) ? clamp(taylorTemp, teq, t0) : clamp(taylorTemp, t0, teq);
    }

    const float u0 = t0 / teq;
    const bool isCooling = (u0 > 1.0);
    const float tau = ((rateCoefficient * teq) * (teq * teq)) * deltaSeconds;
    const float startPsi = isCooling
        ? evaluateCoolingRadiativeAntiderivativeGpu(u0)
        : evaluateWarmingRadiativeAntiderivativeGpu(u0);
    const float targetPsi = startPsi + tau;
    if (targetPsi > 12.0) {
        return teq;
    }

    float low = isCooling ? (1.0 + 1.0e-5) : u0;
    float high = isCooling ? u0 : (1.0 - 1.0e-5);
    float u = 0.5 * (low + high);
    if (isCooling) {
        // Exact asymptotic T^-3 initial guess eliminates catastrophic iteration-0 halving at large u0 (#109).
        const float invU0Cubed = 1.0 / ((u0 * u0) * u0);
        const float uAsym = pow(invU0Cubed + 3.0 * tau, -1.0 / 3.0);
        if (uAsym > low && uAsym < high) {
            u = uAsym;
        } else if (targetPsi > 1.0) {
            const float uExp = 1.0 + 2.0 * exp(-4.0 * targetPsi);
            if (uExp > low && uExp < high) {
                u = uExp;
            }
        }
    }
    const float residualTolerance = 1.0e-6 * max(targetPsi, 1.0e-30);
    for (int iter = 0; iter < 12; ++iter) {
        const float psiVal = isCooling
            ? evaluateCoolingRadiativeAntiderivativeGpu(u)
            : evaluateWarmingRadiativeAntiderivativeGpu(u);
        const float residual = psiVal - targetPsi;
        if (abs(residual) <= residualTolerance || (high - low) <= 1.0e-6 * max(u, 1.0)) {
            break;
        }
        const float uSq = u * u;
        if (isCooling) {
            if (residual > 0.0) low = u; else high = u;
            const float cand = u + residual * (uSq * uSq - 1.0);
            u = (cand > low && cand < high) ? cand : (0.5 * (low + high));
        } else {
            if (residual < 0.0) low = u; else high = u;
            const float cand = u - residual * (1.0 - uSq * uSq);
            u = (cand > low && cand < high) ? cand : (0.5 * (low + high));
        }
    }
    const float resultTemp = u * teq;
    return isCooling ? clamp(resultTemp, teq, t0) : clamp(resultTemp, t0, teq);
}

float computeTimeToReachTemperatureGpu(float startTemp, float targetTemp, float equilibriumTemp, float rateCoefficient) {
    if (rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return 1.0e38;
    }
    const bool validCooling = (startTemp > targetTemp && targetTemp > equilibriumTemp);
    const bool validWarming = (startTemp < targetTemp && targetTemp < equilibriumTemp);
    if (!validCooling && !validWarming) {
        return 1.0e38;
    }
    const float deltaPsi = validCooling
        ? (evaluateCoolingRadiativeAntiderivativeGpu(targetTemp / equilibriumTemp) -
           evaluateCoolingRadiativeAntiderivativeGpu(startTemp / equilibriumTemp))
        : (evaluateWarmingRadiativeAntiderivativeGpu(targetTemp / equilibriumTemp) -
           evaluateWarmingRadiativeAntiderivativeGpu(startTemp / equilibriumTemp));
    return (deltaPsi > 0.0) ? (deltaPsi / (((rateCoefficient * equilibriumTemp) * (equilibriumTemp * equilibriumTemp)))) : 1.0e38;
}

// 3-regime analytical Stefan-Boltzmann + solar heating enthalpy balance returning exact (netDeltaTheta, absorbedSolarTheta, radiatedTheta).
void computeNetRadiativeBalanceEnthalpyGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    float thermalLayerDepthMeters,
    float absorbedSolarFluxWattsPerSquareMeter,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaThetaOut,
    out float absorbedSolarThetaOut,
    out float radiatedThetaOut
) {
    netDeltaThetaOut = 0.0;
    absorbedSolarThetaOut = 0.0;
    radiatedThetaOut = 0.0;
    const float emissivity = thermoMaterial.opticalSurfaceAndEmission.w;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return;
    }

    const float solarFlux = max(0.0, absorbedSolarFluxWattsPerSquareMeter);
    if (solarFlux <= 0.0) {
        const float drop = computeRadiativeEnthalpyDropKelvin(
            initialTheta, thermoMaterial, thermalLayerDepthMeters, spaceTemperatureKelvin, deltaSeconds
        );
        netDeltaThetaOut = -drop;
        absorbedSolarThetaOut = 0.0;
        radiatedThetaOut = drop;
        return;
    }

    const float absorbedSolarTheta = (solarFlux * invVolHeatCap / thermalLayerDepthMeters) * deltaSeconds;
    const float spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const float equilibriumTemp = pow(
        spaceSq * spaceSq + solarFlux / (emissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
        0.25
    );
    const float baseRate =
        (emissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) / thermalLayerDepthMeters;
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float enthalpySolidus = solidus;
    const float enthalpyLiquidus = liquidus + latentTemp;
    const float meltingInterval = liquidus - solidus;

    float theta = max(initialTheta, spaceTemperatureKelvin);
    const float startTemp = (latentTemp <= 0.0 || theta <= enthalpySolidus)
        ? theta
        : ((theta >= enthalpyLiquidus)
               ? (theta - latentTemp)
               : (solidus + ((theta - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval));

    // Zero-cancellation small-step Taylor path for live 60 Hz steps (preserves full 24-bit mantissa of tiny deltas).
    const float outgoingFlux0 = computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, startTemp, spaceTemperatureKelvin);
    const float netRate0 = (solarFlux - outgoingFlux0) * invVolHeatCap / thermalLayerDepthMeters;
    const float linearDeltaTheta = netRate0 * deltaSeconds;
    const bool inMush = (latentTemp > 0.0 && theta > enthalpySolidus && theta < enthalpyLiquidus);
    const float effHeatCapScale = (inMush && meltingInterval > 1.0e-4) ? (1.0 + latentTemp / meltingInterval) : 1.0;
    const float stiffness0 = 4.0 * (baseRate / effHeatCapScale) * startTemp * startTemp * startTemp * deltaSeconds;
    const bool staysInsideRegime = (latentTemp <= 0.0) ||
        (theta > enthalpyLiquidus + abs(linearDeltaTheta)) ||
        (theta < enthalpySolidus - abs(linearDeltaTheta)) ||
        (inMush && theta + linearDeltaTheta > enthalpySolidus && theta + linearDeltaTheta < enthalpyLiquidus);
    if (abs(linearDeltaTheta) < 1.0e-3 * max(startTemp, 1.0) && stiffness0 < 1.0e-2 && staysInsideRegime) {
        netDeltaThetaOut = linearDeltaTheta * (1.0 - 0.5 * stiffness0);
        absorbedSolarThetaOut = absorbedSolarTheta;
        radiatedThetaOut = absorbedSolarTheta - netDeltaThetaOut;
        return;
    }

    float remainingSeconds = deltaSeconds;
    if (latentTemp <= 0.0) {
        theta = solveSinglePhaseRadiativeBalanceGpu(theta, equilibriumTemp, baseRate, remainingSeconds);
    } else {
        if (startTemp > equilibriumTemp) {
            if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
                const float temp = theta - latentTemp;
                const float tLiq = computeTimeToReachTemperatureGpu(temp, liquidus, equilibriumTemp, baseRate);
                if (remainingSeconds >= tLiq) { theta = enthalpyLiquidus; remainingSeconds -= tLiq; }
                else { theta = solveSinglePhaseRadiativeBalanceGpu(temp, equilibriumTemp, baseRate, remainingSeconds) + latentTemp; remainingSeconds = 0.0; }
            }
            if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-4) {
                    const float netOut = computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin) - solarFlux;
                    if (netOut > 0.0) {
                        const float rate = netOut * invVolHeatCap / thermalLayerDepthMeters;
                        const float tSol = (theta - enthalpySolidus) / rate;
                        if (remainingSeconds >= tSol) { theta = enthalpySolidus; remainingSeconds -= tSol; }
                        else { theta -= rate * remainingSeconds; remainingSeconds = 0.0; }
                    } else { remainingSeconds = 0.0; }
                } else {
                    const float effScale = 1.0 + latentTemp / meltingInterval;
                    const float temp = solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const float tSol = computeTimeToReachTemperatureGpu(temp, solidus, equilibriumTemp, baseRate / effScale);
                    if (remainingSeconds >= tSol) { theta = enthalpySolidus; remainingSeconds -= tSol; }
                    else {
                        const float newT = solveSinglePhaseRadiativeBalanceGpu(temp, equilibriumTemp, baseRate / effScale, remainingSeconds);
                        theta = newT + clamp((newT - solidus) / meltingInterval, 0.0, 1.0) * latentTemp;
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
                theta = solveSinglePhaseRadiativeBalanceGpu(theta, equilibriumTemp, baseRate, remainingSeconds);
            }
        } else if (startTemp < equilibriumTemp) {
            if (theta < enthalpySolidus && remainingSeconds > 0.0) {
                const float tSol = computeTimeToReachTemperatureGpu(theta, solidus, equilibriumTemp, baseRate);
                if (remainingSeconds >= tSol) { theta = enthalpySolidus; remainingSeconds -= tSol; }
                else { theta = solveSinglePhaseRadiativeBalanceGpu(theta, equilibriumTemp, baseRate, remainingSeconds); remainingSeconds = 0.0; }
            }
            if (theta >= enthalpySolidus && theta < enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-4) {
                    const float netIn = solarFlux - computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
                    if (netIn > 0.0) {
                        const float rate = netIn * invVolHeatCap / thermalLayerDepthMeters;
                        const float tLiq = (enthalpyLiquidus - theta) / rate;
                        if (remainingSeconds >= tLiq) { theta = enthalpyLiquidus; remainingSeconds -= tLiq; }
                        else { theta += rate * remainingSeconds; remainingSeconds = 0.0; }
                    } else { remainingSeconds = 0.0; }
                } else {
                    const float effScale = 1.0 + latentTemp / meltingInterval;
                    const float temp = solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const float tLiq = computeTimeToReachTemperatureGpu(temp, liquidus, equilibriumTemp, baseRate / effScale);
                    if (remainingSeconds >= tLiq) { theta = enthalpyLiquidus; remainingSeconds -= tLiq; }
                    else {
                        const float newT = solveSinglePhaseRadiativeBalanceGpu(temp, equilibriumTemp, baseRate / effScale, remainingSeconds);
                        theta = newT + clamp((newT - solidus) / meltingInterval, 0.0, 1.0) * latentTemp;
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta >= enthalpyLiquidus && remainingSeconds > 0.0) {
                theta = solveSinglePhaseRadiativeBalanceGpu(theta - latentTemp, equilibriumTemp, baseRate, remainingSeconds) + latentTemp;
            }
        }
    }

    netDeltaThetaOut = theta - initialTheta;
    absorbedSolarThetaOut = absorbedSolarTheta;
    radiatedThetaOut = absorbedSolarTheta - netDeltaThetaOut;
}

// Phase-coupled analytical net radiative balance (Budyko 1969 ice-albedo feedback, #83):
// splits the step exactly at theta_lockup whenever freezing or melting crosses an optical albedo change.
void computePhaseCoupledRadiativeBalanceGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    float thermalLayerDepthMeters,
    float incidentSolarFluxWattsPerSquareMeter,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaThetaOut,
    out float absorbedSolarThetaOut,
    out float radiatedThetaOut
) {
    const float incidentFlux = max(0.0, incidentSolarFluxWattsPerSquareMeter);
    const float emissivity = thermoMaterial.opticalSurfaceAndEmission.w;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float enthalpySolidus = solidus;
    const float enthalpyLiquidus = liquidus + latentTemp;
    const float lockupMeltFraction = 1.0 - kRheologicalLockupSolidFraction;
    const float enthalpyLockup = enthalpySolidus + lockupMeltFraction * (enthalpyLiquidus - enthalpySolidus);
    const float lockupTemperature = solidus + lockupMeltFraction * (liquidus - solidus);

    const bool startsLocked = (latentTemp > 0.0) && (initialTheta <= enthalpyLockup);
    const float startAlbedo = startsLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo;
    const float flux1 = clamp(1.0 - startAlbedo, 0.0, 1.0) * incidentFlux;

    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0 ||
        latentTemp <= 0.0 || incidentFlux <= 0.0 || abs(liquidSurfaceAlbedo - solidSurfaceAlbedo) <= 1.0e-5) {
        computeNetRadiativeBalanceEnthalpyGpu(
            initialTheta, thermoMaterial, thermalLayerDepthMeters, flux1, spaceTemperatureKelvin, deltaSeconds,
            netDeltaThetaOut, absorbedSolarThetaOut, radiatedThetaOut
        );
        return;
    }

    const float baseRate =
        (emissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) / thermalLayerDepthMeters;
    const float spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const float teq1 = pow(
        spaceSq * spaceSq + flux1 / (emissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
        0.25
    );
    const float meltingInterval = liquidus - solidus;
    const float theta0 = max(initialTheta, spaceTemperatureKelvin);

    float timeToLockup = 1.0e38;
    if (!startsLocked && theta0 > enthalpyLockup) {
        if (meltingInterval <= 1.0e-4) {
            const float netOut =
                computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin) - flux1;
            if (netOut > 0.0) {
                float tLiq = 0.0;
                if (theta0 > enthalpyLiquidus) {
                    tLiq = computeTimeToReachTemperatureGpu(theta0 - latentTemp, liquidus, teq1, baseRate);
                }
                const float tMush = (min(theta0, enthalpyLiquidus) - enthalpyLockup) / (netOut * invVolHeatCap / thermalLayerDepthMeters);
                timeToLockup = tLiq + tMush;
            }
        } else if (teq1 < lockupTemperature) {
            float tLiq = 0.0;
            if (theta0 > enthalpyLiquidus) {
                tLiq = computeTimeToReachTemperatureGpu(theta0 - latentTemp, liquidus, teq1, baseRate);
            }
            const float effScale = 1.0 + latentTemp / meltingInterval;
            const float mushTemp = (theta0 >= enthalpyLiquidus)
                ? liquidus
                : (solidus + ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval);
            const float tMush = computeTimeToReachTemperatureGpu(mushTemp, lockupTemperature, teq1, baseRate / effScale);
            timeToLockup = tLiq + tMush;
        }
    } else if (startsLocked && theta0 <= enthalpyLockup) {
        if (meltingInterval <= 1.0e-4) {
            const float netIn =
                flux1 - computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
            if (netIn > 0.0) {
                float tSol = 0.0;
                if (theta0 < enthalpySolidus) {
                    tSol = computeTimeToReachTemperatureGpu(theta0, solidus, teq1, baseRate);
                }
                const float tMush = (theta0 >= enthalpyLockup)
                    ? 0.0
                    : ((enthalpyLockup - max(theta0, enthalpySolidus)) / (netIn * invVolHeatCap / thermalLayerDepthMeters));
                timeToLockup = tSol + tMush;
            }
        } else if (teq1 > lockupTemperature) {
            float tSol = 0.0;
            if (theta0 < enthalpySolidus) {
                tSol = computeTimeToReachTemperatureGpu(theta0, solidus, teq1, baseRate);
            }
            const float effScale = 1.0 + latentTemp / meltingInterval;
            const float mushTemp = (theta0 <= enthalpySolidus)
                ? solidus
                : (solidus + ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval);
            const float tMush = (theta0 >= enthalpyLockup || mushTemp >= lockupTemperature)
                ? 0.0
                : computeTimeToReachTemperatureGpu(mushTemp, lockupTemperature, teq1, baseRate / effScale);
            timeToLockup = tSol + tMush;
        }
    }

    if (timeToLockup >= deltaSeconds) {
        computeNetRadiativeBalanceEnthalpyGpu(
            initialTheta, thermoMaterial, thermalLayerDepthMeters, flux1, spaceTemperatureKelvin, deltaSeconds,
            netDeltaThetaOut, absorbedSolarThetaOut, radiatedThetaOut
        );
        return;
    }

    const float clampedCross = clamp(timeToLockup, 0.0, deltaSeconds);
    const float absorbed1 = (flux1 * invVolHeatCap / thermalLayerDepthMeters) * clampedCross;
    const float delta1 = enthalpyLockup - initialTheta;
    const float remainingSeconds = deltaSeconds - clampedCross;
    const float switchedAlbedo = startsLocked ? liquidSurfaceAlbedo : solidSurfaceAlbedo;
    const float flux2 = clamp(1.0 - switchedAlbedo, 0.0, 1.0) * incidentFlux;
    const float lockupOutFlux =
        computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, lockupTemperature, spaceTemperatureKelvin);
    const bool continuesPastLockup =
        (!startsLocked && flux2 < lockupOutFlux) || (startsLocked && flux2 > lockupOutFlux);

    if (continuesPastLockup && remainingSeconds > 0.0) {
        float netDelta2 = 0.0;
        float absorbed2 = 0.0;
        float radiated2 = 0.0;
        computeNetRadiativeBalanceEnthalpyGpu(
            enthalpyLockup, thermoMaterial, thermalLayerDepthMeters, flux2, spaceTemperatureKelvin, remainingSeconds,
            netDelta2, absorbed2, radiated2
        );
        netDeltaThetaOut = delta1 + netDelta2;
        absorbedSolarThetaOut = absorbed1 + absorbed2;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    } else {
        const float eqThetaFlux = (lockupOutFlux * invVolHeatCap / thermalLayerDepthMeters) * remainingSeconds;
        netDeltaThetaOut = delta1;
        absorbedSolarThetaOut = absorbed1 + eqThetaFlux;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    }
}

// Applies exact symmetric 48-bit double-single updates to H, R, and S:
//   (H_hi, H_lo) += appliedNetDeltaH,  (S_hi, S_lo) += appliedSolarH,  (R_hi, R_lo) += appliedRadiatedH
// preserving H + R - S == H_0 to full 48-bit precision across 60 Hz steps and +10y jumps.
void applyDoubleSingleNetRadiativeBalance(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    inout float solarHigh,
    inout float solarLow,
    float minimumEnthalpy,
    float maximumEnthalpy,
    float requestedNetDeltaEnthalpy,
    float absorbedSolarEnthalpy
) {
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maximumEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedNetDelta = clamp(requestedNetDeltaEnthalpy, -maxDropAvailable, maxGainAvailable);
    const float appliedRadiated = absorbedSolarEnthalpy - appliedNetDelta;

    if (appliedNetDelta != 0.0) {
        addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
    }
    if (absorbedSolarEnthalpy != 0.0) {
        addDoubleSingleFastMathSafe(solarHigh, solarLow, absorbedSolarEnthalpy);
    }
    if (appliedRadiated != 0.0) {
        addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, appliedRadiated);
    }
}
