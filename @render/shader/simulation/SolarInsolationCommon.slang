#pragma once
// Cohesive GPU solar insolation (Berger 1978), 3-regime net radiative balance, and 48-bit double-single budget helpers (336 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

static const float kPi = 3.14159265358979323846;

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

// Berger (1978) eq. 1 exact Milankovitch daily-mean absorbed solar flux [W/m^2].
float computeDailyMeanSolarFluxGpu(
    float latitudeSine,
    float solarDeclinationRadians,
    float solarConstantWattsPerSquareMeter,
    float surfaceAlbedo
) {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const float absorptivity = clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    const float sinLat = clamp(latitudeSine, -1.0, 1.0);
    const float cosLat = sqrt(max(0.0, 1.0 - sinLat * sinLat));
    const float sinDec = sin(solarDeclinationRadians);
    const float cosDec = cos(solarDeclinationRadians);
    const float denom = cosLat * cosDec;

    float sunsetHourAngle = 0.0;
    if (denom <= 1.0e-6) {
        sunsetHourAngle = (sinLat * sinDec >= 0.0) ? kPi : 0.0;
    } else {
        sunsetHourAngle = acos(clamp(-(sinLat * sinDec) / denom, -1.0, 1.0));
    }
    const float dailyMeanCos = (sunsetHourAngle * sinLat * sinDec + cosLat * cosDec * sin(sunsetHourAngle)) / kPi;
    return absorptivity * solarConstantWattsPerSquareMeter * max(0.0, dailyMeanCos);
}

float computeJumpSolarFluxGpu(
    float3 unitNormal,
    float4 sunDirectionAndSolarConstant,
    float4 seasonalDeclinationsRadians,
    float4 seasonalWeights,
    float4 solarJumpModeAndAnchor,
    float surfaceAlbedo
) {
    const float solarConstant = sunDirectionAndSolarConstant.w;
    if (solarConstant <= 0.0) {
        return 0.0;
    }
    const float mode = solarJumpModeAndAnchor.x;
    if (mode < 0.5) {
        return computeInstantaneousSolarFluxGpu(unitNormal, sunDirectionAndSolarConstant.xyz, solarConstant, surfaceAlbedo);
    }
    const float sinLat = clamp(unitNormal.y, -1.0, 1.0);
    if (mode > 1.5) {
        // 12-point full orbital year average matching CPU PlanetaryAstronomy.cpp.
        const float sinObliquity = sin(solarJumpModeAndAnchor.z);
        float sumFlux = 0.0;
        for (int idx = 0; idx < 12; ++idx) {
            const float lambda = (float(idx) + 0.5) * (2.0 * kPi / 12.0);
            const float decl = asin(clamp(sinObliquity * sin(lambda), -1.0, 1.0));
            sumFlux += computeDailyMeanSolarFluxGpu(sinLat, decl, solarConstant, surfaceAlbedo);
        }
        return sumFlux / 12.0;
    }
    return seasonalWeights.x * computeDailyMeanSolarFluxGpu(sinLat, seasonalDeclinationsRadians.x, solarConstant, surfaceAlbedo) +
           seasonalWeights.y * computeDailyMeanSolarFluxGpu(sinLat, seasonalDeclinationsRadians.y, solarConstant, surfaceAlbedo) +
           seasonalWeights.z * computeDailyMeanSolarFluxGpu(sinLat, seasonalDeclinationsRadians.z, solarConstant, surfaceAlbedo) +
           seasonalWeights.w * computeDailyMeanSolarFluxGpu(sinLat, seasonalDeclinationsRadians.w, solarConstant, surfaceAlbedo);
}

float evaluateRadiativeBalanceAntiderivativeGpu(float normalizedTemperature) {
    const float u = max(normalizedTemperature, 0.0);
    const float dist = max(abs(1.0 - u), 1.0e-6);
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
    const float tau = rateCoefficient * teq * teq * teq * deltaSeconds;
    const float targetPsi = evaluateRadiativeBalanceAntiderivativeGpu(u0) + tau;
    if (targetPsi > 12.0) {
        return teq;
    }

    const bool isCooling = (u0 > 1.0);
    float low = isCooling ? (1.0 + 1.0e-5) : u0;
    float high = isCooling ? u0 : (1.0 - 1.0e-5);
    float u = 0.5 * (low + high);
    for (int iter = 0; iter < 12; ++iter) {
        const float psiVal = evaluateRadiativeBalanceAntiderivativeGpu(u);
        const float residual = psiVal - targetPsi;
        if (abs(residual) < 1.0e-6) {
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
    const float deltaPsi =
        evaluateRadiativeBalanceAntiderivativeGpu(targetTemp / equilibriumTemp) -
        evaluateRadiativeBalanceAntiderivativeGpu(startTemp / equilibriumTemp);
    return (deltaPsi > 0.0) ? (deltaPsi / (rateCoefficient * equilibriumTemp * equilibriumTemp * equilibriumTemp)) : 1.0e38;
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
