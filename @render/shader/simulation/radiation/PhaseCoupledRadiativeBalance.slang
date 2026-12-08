// Phase-coupled radiation walks consecutive enthalpy regimes and splits the interval at the material transition with one energy ledger. (279 lines)
#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/BackgroundRadiativeExchange.slang"
#include "simulation/radiation/ColumnRadiativeBalance.slang"
#include "simulation/radiation/RadiativeEquilibrium.slang"
#include "simulation/radiation/RadiativeTransitionTime.slang"

// Phase-coupled analytical net radiative balance (Budyko 1969 ice-albedo feedback, #83; phase-coupled thermal emissivity, #118):
// splits the step exactly at theta_lockup whenever freezing or melting crosses an optical albedo or emissivity change.
void computePhaseCoupledRadiativeBalanceGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    GpuMaterialParameters opticalMaterialWithoutPhaseTransition,
    float thermalLayerDepthMeters,
    float incidentSolarFluxWattsPerSquareMeter,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    bool applyLongwaveExchange,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaThetaOut,
    out float absorbedSolarThetaOut,
    out float radiatedThetaOut
) {
    const float incidentFlux = max(0.0, incidentSolarFluxWattsPerSquareMeter);
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const bool hasPhaseTransition = (latentTemp > 0.0);
    const float rawSolidRatio = thermoMaterial.phaseThermalAndOptical.x;
    const float solidHeatCapacityRatio = (hasPhaseTransition && rawSolidRatio > 0.0) ? rawSolidRatio : 1.0;
    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float meltingInterval = liquidus - solidus;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float enthalpySolidus = solidHeatCapacityRatio * solidus;
    const float liquidEnthalpyOffset =
        latentTemp - 0.5 * (1.0 - solidHeatCapacityRatio) * (solidus + liquidus);
    const float enthalpyLiquidus = liquidus + liquidEnthalpyOffset;
    const float lockupMeltFraction = 1.0 - kRheologicalLockupSolidFraction;
    const float enthalpyLockup = enthalpySolidus + lockupMeltFraction * (enthalpyLiquidus - enthalpySolidus);
    const float lockupTemperature = solidus + lockupMeltFraction * meltingInterval;

    const bool startsLocked = hasPhaseTransition && (initialTheta <= enthalpyLockup);
    const float startAlbedo = hasPhaseTransition
        ? (startsLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo)
        : computeSurfaceSolarAlbedoGpu(opticalMaterialWithoutPhaseTransition);
    const float startEmissivity = applyLongwaveExchange
        ? (hasPhaseTransition
               ? (startsLocked ? solidThermalEmissivity : liquidThermalEmissivity)
               : opticalMaterialWithoutPhaseTransition.opticalSurfaceAndEmission.w)
        : 0.0;
    const float flux1 = clamp(1.0 - startAlbedo, 0.0, 1.0) * incidentFlux;
    const bool hasAlbedoTransition = (incidentFlux > 0.0) && (abs(liquidSurfaceAlbedo - solidSurfaceAlbedo) > 1.0e-5);
    const bool hasEmissivityTransition =
        applyLongwaveExchange && abs(liquidThermalEmissivity - solidThermalEmissivity) > 1.0e-5;

    float segmentInitialEnthalpy = initialTheta;
    float segmentThermalEmissivity = startEmissivity;
    float segmentAbsorbedSolarFlux = flux1;
    float segmentDurationSeconds = deltaSeconds;
    float prefixNetDeltaEnthalpy = 0.0;
    float prefixAbsorbedSolarEnthalpy = 0.0;
    bool runSegmentBalance = true;

    if (deltaSeconds > 0.0 && invVolHeatCap > 0.0 && thermalLayerDepthMeters > 0.0 &&
        hasPhaseTransition && (hasAlbedoTransition || hasEmissivityTransition)) {
        const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
        const float baseRate =
            (startEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) /
            thermalLayerDepthMeters;
        const float initialEquilibriumTemperatureKelvin = computeRadiativeEquilibriumTemperatureKelvinGpu(
            clampedSpaceTemperatureKelvin,
            flux1,
            startEmissivity
        );
        const float theta0 = max(initialTheta, 0.0);

        float timeToLockup = 1.0e38;
        if (startEmissivity <= 0.0) {
            if (startsLocked && flux1 > 0.0) {
                const float absorbedEnthalpyRate = flux1 * invVolHeatCap / thermalLayerDepthMeters;
                timeToLockup = (enthalpyLockup - theta0) / absorbedEnthalpyRate;
            }
        } else if (!startsLocked && theta0 > enthalpyLockup) {
            if (meltingInterval <= 1.0e-4) {
                const float netOut =
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        startEmissivity, solidus, clampedSpaceTemperatureKelvin
                    ) -
                    flux1;
                if (netOut > 0.0) {
                    float timeInLiquid = 0.0;
                    if (theta0 > enthalpyLiquidus) {
                        timeInLiquid = computeTimeToReachRadiativeTemperatureGpu(
                            theta0 - liquidEnthalpyOffset, liquidus, initialEquilibriumTemperatureKelvin, baseRate
                        );
                    }
                    const float timeInMush =
                        (min(theta0, enthalpyLiquidus) - enthalpyLockup) /
                        (netOut * invVolHeatCap / thermalLayerDepthMeters);
                    timeToLockup = timeInLiquid + timeInMush;
                }
            } else if (initialEquilibriumTemperatureKelvin < lockupTemperature) {
                float timeInLiquid = 0.0;
                if (theta0 > enthalpyLiquidus) {
                    timeInLiquid = computeTimeToReachRadiativeTemperatureGpu(
                        theta0 - liquidEnthalpyOffset, liquidus, initialEquilibriumTemperatureKelvin, baseRate
                    );
                }
                const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                const float mushTemperature = (theta0 >= enthalpyLiquidus)
                    ? liquidus
                    : (solidus +
                       ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                           meltingInterval);
                const float timeInMush = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperature, lockupTemperature, initialEquilibriumTemperatureKelvin, baseRate / effectiveScale
                );
                timeToLockup = timeInLiquid + timeInMush;
            }
        } else if (startsLocked && theta0 <= enthalpyLockup) {
            if (meltingInterval <= 1.0e-4) {
                const float netIn =
                    flux1 -
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        startEmissivity, solidus, clampedSpaceTemperatureKelvin
                    );
                if (netIn > 0.0) {
                    float timeInSolid = 0.0;
                    if (theta0 < enthalpySolidus) {
                        timeInSolid = computeTimeToReachRadiativeTemperatureGpu(
                            theta0 / solidHeatCapacityRatio,
                            solidus,
                            initialEquilibriumTemperatureKelvin,
                            baseRate / solidHeatCapacityRatio
                        );
                    }
                    const float timeInMush = (theta0 >= enthalpyLockup)
                        ? 0.0
                        : ((enthalpyLockup - max(theta0, enthalpySolidus)) /
                           (netIn * invVolHeatCap / thermalLayerDepthMeters));
                    timeToLockup = timeInSolid + timeInMush;
                }
            } else if (initialEquilibriumTemperatureKelvin > lockupTemperature) {
                float timeInSolid = 0.0;
                if (theta0 < enthalpySolidus) {
                    timeInSolid = computeTimeToReachRadiativeTemperatureGpu(
                        theta0 / solidHeatCapacityRatio,
                        solidus,
                        initialEquilibriumTemperatureKelvin,
                        baseRate / solidHeatCapacityRatio
                    );
                }
                const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                const float mushTemperature = (theta0 <= enthalpySolidus)
                    ? solidus
                    : (solidus +
                       ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                           meltingInterval);
                const float timeInMush = (theta0 >= enthalpyLockup || mushTemperature >= lockupTemperature)
                    ? 0.0
                    : computeTimeToReachRadiativeTemperatureGpu(
                          mushTemperature,
                          lockupTemperature,
                          initialEquilibriumTemperatureKelvin,
                          baseRate / effectiveScale
                      );
                timeToLockup = timeInSolid + timeInMush;
            }
        }

        if (timeToLockup < deltaSeconds) {
            const float clampedCross = clamp(timeToLockup, 0.0, deltaSeconds);
            const float absorbed1 = (flux1 * invVolHeatCap / thermalLayerDepthMeters) * clampedCross;
            const float delta1 = enthalpyLockup - initialTheta;
            const float remainingSeconds = deltaSeconds - clampedCross;
            const float switchedAlbedo = startsLocked ? liquidSurfaceAlbedo : solidSurfaceAlbedo;
            const float switchedEmissivity = applyLongwaveExchange
                ? (startsLocked ? liquidThermalEmissivity : solidThermalEmissivity)
                : 0.0;
            const float flux2 = clamp(1.0 - switchedAlbedo, 0.0, 1.0) * incidentFlux;
            const float lockupOutFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
                switchedEmissivity, lockupTemperature, clampedSpaceTemperatureKelvin
            );
            const bool continuesPastLockup =
                (!startsLocked && flux2 < lockupOutFlux) || (startsLocked && flux2 > lockupOutFlux);

            if (continuesPastLockup && remainingSeconds > 0.0) {
                prefixNetDeltaEnthalpy = delta1;
                prefixAbsorbedSolarEnthalpy = absorbed1;
                segmentInitialEnthalpy = enthalpyLockup;
                segmentThermalEmissivity = switchedEmissivity;
                segmentAbsorbedSolarFlux = flux2;
                segmentDurationSeconds = remainingSeconds;
            } else {
                const float equilibriumEnthalpyFlux =
                    (lockupOutFlux * invVolHeatCap / thermalLayerDepthMeters) * remainingSeconds;
                netDeltaThetaOut = delta1;
                absorbedSolarThetaOut = absorbed1 + equilibriumEnthalpyFlux;
                radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
                runSegmentBalance = false;
            }
        }
    }

    // Single call site avoids 3x inlining of computeNetRadiativeBalanceEnthalpyGpu across Metal/DXIL (#133 Pass 2).
    if (runSegmentBalance) {
        float segmentNetDeltaEnthalpy = 0.0;
        float segmentAbsorbedSolarEnthalpy = 0.0;
        float segmentRadiatedEnthalpy = 0.0;
        computeNetRadiativeBalanceEnthalpyGpu(
            segmentInitialEnthalpy,
            thermoMaterial,
            segmentThermalEmissivity,
            thermalLayerDepthMeters,
            segmentAbsorbedSolarFlux,
            spaceTemperatureKelvin,
            segmentDurationSeconds,
            segmentNetDeltaEnthalpy,
            segmentAbsorbedSolarEnthalpy,
            segmentRadiatedEnthalpy
        );
        netDeltaThetaOut = prefixNetDeltaEnthalpy + segmentNetDeltaEnthalpy;
        absorbedSolarThetaOut = prefixAbsorbedSolarEnthalpy + segmentAbsorbedSolarEnthalpy;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    }
}

// Applies exact symmetric 48-bit double-single updates to H, R, and S:
//   (H_hi, H_lo) += appliedNetDeltaH,  (S_hi, S_lo) += appliedSolarH,  (R_hi, R_lo) += appliedRadiatedH
// preserving H + R - S == H_0 to full 48-bit precision across 60 Hz steps and +10y jumps.
// Returns the shortwave heat credited to the column, in depth-temperature units.
float applyDoubleSingleNetRadiativeBalance(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    inout float solarHigh,
    inout float solarLow,
    float minimumEnthalpy,
    float maximumEnthalpy,
    float requestedNetDeltaEnthalpy,
    float absorbedSolarEnthalpy,
    bool applyLongwaveExchange
) {
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maximumEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedNetDelta = clamp(requestedNetDeltaEnthalpy, -maxDropAvailable, maxGainAvailable);

    if (!applyLongwaveExchange) {
        // Only heat accepted by the column counts as absorption at the configured enthalpy cap.
        // There is no longwave exchange to book the difference against.
        if (appliedNetDelta != 0.0) {
            addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
            addDoubleSingleFastMathSafe(solarHigh, solarLow, appliedNetDelta);
        }
        return appliedNetDelta;
    }

    // Accumulate solar and negative net enthalpy delta directly in 48-bit double-single so
    // H + R - S == H_0 holds to full 48-bit precision even over 1 kyr - 1 Myr steps where
    // absorbedSolarEnthalpy >> |appliedNetDelta| (#97).
    if (appliedNetDelta != 0.0) {
        addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
        addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, -appliedNetDelta);
    }
    if (absorbedSolarEnthalpy != 0.0) {
        addDoubleSingleFastMathSafe(solarHigh, solarLow, absorbedSolarEnthalpy);
        addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, absorbedSolarEnthalpy);
    }
    return absorbedSolarEnthalpy;
}
