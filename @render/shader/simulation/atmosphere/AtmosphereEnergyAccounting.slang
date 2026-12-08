#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/interior/GeothermalEnergyAccounting.slang"

// Exact fast-math-safe 48-bit product of two FP32 values via 12x12-bit Dekker splitting (Dekker 1971).
void multiplyTwoFloatsExactGpu(
    float firstFactor,
    float secondFactor,
    out float productHighOut,
    out float productLowOut
) {
    const float firstHigh = truncateFloatMantissa12Gpu(firstFactor);
    const float firstLow = firstFactor - firstHigh;
    const float secondHigh = truncateFloatMantissa12Gpu(secondFactor);
    const float secondLow = secondFactor - secondHigh;

    const float highProduct = firstHigh * secondHigh;
    const float crossProductFirst = firstHigh * secondLow;
    const float crossProductSecond = firstLow * secondHigh;
    const float lowProduct = firstLow * secondLow;

    productHighOut = highProduct;
    productLowOut = 0.0;
    addDoubleSingleFastMathSafe(productHighOut, productLowOut, crossProductFirst);
    addDoubleSingleFastMathSafe(productHighOut, productLowOut, crossProductSecond);
    addDoubleSingleFastMathSafe(productHighOut, productLowOut, lowProduct);
}

// Converts a realized surface depth-enthalpy increment (depth * deltaTheta [m*K]) into exact 48-bit
// areal energy [J/m^2] matching double(density) * double(specificHeat) * double(surfaceDepthDeltaTheta).
void convertSurfaceDepthDeltaThetaToJoulesExactGpu(
    float surfaceDepthDeltaTheta,
    float referenceDensityKilogramsPerCubicMeter,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    out float energyJoulesPerSquareMeterHighOut,
    out float energyJoulesPerSquareMeterLowOut
) {
    if (surfaceDepthDeltaTheta == 0.0 ||
        referenceDensityKilogramsPerCubicMeter <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        energyJoulesPerSquareMeterHighOut = 0.0;
        energyJoulesPerSquareMeterLowOut = 0.0;
        return;
    }

    float volumetricHeatCapacityHigh = 0.0;
    float volumetricHeatCapacityLow = 0.0;
    multiplyTwoFloatsExactGpu(
        referenceDensityKilogramsPerCubicMeter,
        specificHeatCapacityJoulesPerKilogramKelvin,
        volumetricHeatCapacityHigh,
        volumetricHeatCapacityLow
    );

    multiplyTwoFloatsExactGpu(
        surfaceDepthDeltaTheta,
        volumetricHeatCapacityHigh,
        energyJoulesPerSquareMeterHighOut,
        energyJoulesPerSquareMeterLowOut
    );
    if (volumetricHeatCapacityLow != 0.0) {
        addDoubleSingleFastMathSafe(
            energyJoulesPerSquareMeterHighOut,
            energyJoulesPerSquareMeterLowOut,
            surfaceDepthDeltaTheta * volumetricHeatCapacityLow
        );
    }
}

// Consumes pending surface outgassing mass [kg/m^2] and enthalpy [J/m^2] into the lower layer and
// cumulative 48-bit ledgers before radiative-convective evolution (#383, #102, #18).
// Pending enthalpy is booked only when the post-outgassing lower layer mass is strictly positive.
void consumeAtmosphereOutgassingSourceGpu(
    inout PlanetAtmosphereCellState atmosphereState
) {
    const float pendingOutgassingMass = max(0.0, atmosphereState.outgassingSourceAndInstantaneousFluxes.x);
    const float pendingOutgassingEnthalpy = max(0.0, atmosphereState.outgassingSourceAndInstantaneousFluxes.y);

    float lowerLayerMassHigh = atmosphereState.layerColumnMassDoubleSingle.x;
    float lowerLayerMassLow = atmosphereState.layerColumnMassDoubleSingle.y;
    float lowerLayerEnthalpyHigh = atmosphereState.layerEnthalpyDoubleSingle.x;
    float lowerLayerEnthalpyLow = atmosphereState.layerEnthalpyDoubleSingle.y;
    float cumulativeOutgassedMassHigh = atmosphereState.cumulativeOutgassedLedger.x;
    float cumulativeOutgassedMassLow = atmosphereState.cumulativeOutgassedLedger.y;
    float cumulativeOutgassedEnthalpyHigh = atmosphereState.cumulativeOutgassedLedger.z;
    float cumulativeOutgassedEnthalpyLow = atmosphereState.cumulativeOutgassedLedger.w;

    const float lowerLayerMassBeforeOutgassing = max(0.0, lowerLayerMassHigh + lowerLayerMassLow);
    const float3 lowerLayerMomentum = atmosphereState.lowerLayerMomentumAndTemperature.xyz;
    const float kineticEnergyBeforeOutgassing = (lowerLayerMassBeforeOutgassing > 0.0)
        ? (0.5 * dot(lowerLayerMomentum, lowerLayerMomentum) / lowerLayerMassBeforeOutgassing)
        : 0.0;

    if (pendingOutgassingMass > 0.0) {
        addDoubleSingleFastMathSafe(lowerLayerMassHigh, lowerLayerMassLow, pendingOutgassingMass);
        addDoubleSingleFastMathSafe(cumulativeOutgassedMassHigh, cumulativeOutgassedMassLow, pendingOutgassingMass);
    }

    const float lowerLayerMassAfterOutgassing = max(0.0, lowerLayerMassHigh + lowerLayerMassLow);
    if (pendingOutgassingMass > 0.0 && lowerLayerMassAfterOutgassing > 0.0 && kineticEnergyBeforeOutgassing > 0.0) {
        const float kineticEnergyAfterOutgassing =
            0.5 * dot(lowerLayerMomentum, lowerLayerMomentum) / lowerLayerMassAfterOutgassing;
        const float outgassingKineticDissipation = max(0.0, kineticEnergyBeforeOutgassing - kineticEnergyAfterOutgassing);
        if (outgassingKineticDissipation > 0.0) {
            addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, outgassingKineticDissipation);
        }
    }
    if (pendingOutgassingEnthalpy > 0.0 && lowerLayerMassAfterOutgassing > 0.0) {
        addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, pendingOutgassingEnthalpy);
        addDoubleSingleFastMathSafe(
            cumulativeOutgassedEnthalpyHigh,
            cumulativeOutgassedEnthalpyLow,
            pendingOutgassingEnthalpy
        );
    }

    atmosphereState.layerColumnMassDoubleSingle.xy = float2(lowerLayerMassHigh, lowerLayerMassLow);
    atmosphereState.layerEnthalpyDoubleSingle.xy = float2(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow);
    atmosphereState.outgassingSourceAndInstantaneousFluxes.xy = float2(0.0, 0.0);
    atmosphereState.cumulativeOutgassedLedger = float4(
        cumulativeOutgassedMassHigh,
        cumulativeOutgassedMassLow,
        cumulativeOutgassedEnthalpyHigh,
        cumulativeOutgassedEnthalpyLow
    );
}

// Applies exact paired 48-bit surface, lower-layer, upper-layer, and top-of-atmosphere radiative/solar
// energy updates so E_surface + E_lower + E_upper + R_TOA - S_TOA == const to full 48-bit precision.
// Returns the realized top-of-atmosphere absorbed solar energy [J/m^2] credited for this substep.
float applyAtmosphereRadiativeStepClosureGpu(
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout float lowerLayerEnthalpyHigh,
    inout float lowerLayerEnthalpyLow,
    inout float upperLayerEnthalpyHigh,
    inout float upperLayerEnthalpyLow,
    inout float cumulativeTopOfAtmosphereRadiatedHigh,
    inout float cumulativeTopOfAtmosphereRadiatedLow,
    inout float cumulativeTopOfAtmosphereAbsorbedSolarHigh,
    inout float cumulativeTopOfAtmosphereAbsorbedSolarLow,
    float referenceDensityKilogramsPerCubicMeter,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float appliedSurfaceDepthDeltaTheta,
    float appliedLowerLayerEnthalpyDelta,
    float appliedUpperLayerEnthalpyDelta,
    float requestedTopOfAtmosphereAbsorbedSolarJoules,
    bool applyLongwaveExchange
) {
    float realizedSurfaceEnergyHigh = 0.0;
    float realizedSurfaceEnergyLow = 0.0;
    if (appliedSurfaceDepthDeltaTheta != 0.0) {
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, appliedSurfaceDepthDeltaTheta);
        convertSurfaceDepthDeltaThetaToJoulesExactGpu(
            appliedSurfaceDepthDeltaTheta,
            referenceDensityKilogramsPerCubicMeter,
            specificHeatCapacityJoulesPerKilogramKelvin,
            realizedSurfaceEnergyHigh,
            realizedSurfaceEnergyLow
        );
    }
    if (appliedLowerLayerEnthalpyDelta != 0.0) {
        addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, appliedLowerLayerEnthalpyDelta);
    }
    if (appliedUpperLayerEnthalpyDelta != 0.0) {
        addDoubleSingleFastMathSafe(upperLayerEnthalpyHigh, upperLayerEnthalpyLow, appliedUpperLayerEnthalpyDelta);
    }

    if (!applyLongwaveExchange) {
        // Without longwave radiation to space, only energy accepted by the column counts as absorbed solar.
        if (realizedSurfaceEnergyHigh != 0.0) {
            addDoubleSingleFastMathSafe(
                cumulativeTopOfAtmosphereAbsorbedSolarHigh,
                cumulativeTopOfAtmosphereAbsorbedSolarLow,
                realizedSurfaceEnergyHigh
            );
        }
        if (realizedSurfaceEnergyLow != 0.0) {
            addDoubleSingleFastMathSafe(
                cumulativeTopOfAtmosphereAbsorbedSolarHigh,
                cumulativeTopOfAtmosphereAbsorbedSolarLow,
                realizedSurfaceEnergyLow
            );
        }
        if (appliedLowerLayerEnthalpyDelta != 0.0) {
            addDoubleSingleFastMathSafe(
                cumulativeTopOfAtmosphereAbsorbedSolarHigh,
                cumulativeTopOfAtmosphereAbsorbedSolarLow,
                appliedLowerLayerEnthalpyDelta
            );
        }
        if (appliedUpperLayerEnthalpyDelta != 0.0) {
            addDoubleSingleFastMathSafe(
                cumulativeTopOfAtmosphereAbsorbedSolarHigh,
                cumulativeTopOfAtmosphereAbsorbedSolarLow,
                appliedUpperLayerEnthalpyDelta
            );
        }
        return (realizedSurfaceEnergyHigh + realizedSurfaceEnergyLow) +
               appliedLowerLayerEnthalpyDelta +
               appliedUpperLayerEnthalpyDelta;
    }

    if (requestedTopOfAtmosphereAbsorbedSolarJoules != 0.0) {
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereAbsorbedSolarHigh,
            cumulativeTopOfAtmosphereAbsorbedSolarLow,
            requestedTopOfAtmosphereAbsorbedSolarJoules
        );
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereRadiatedHigh,
            cumulativeTopOfAtmosphereRadiatedLow,
            requestedTopOfAtmosphereAbsorbedSolarJoules
        );
    }
    if (realizedSurfaceEnergyHigh != 0.0) {
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereRadiatedHigh,
            cumulativeTopOfAtmosphereRadiatedLow,
            -realizedSurfaceEnergyHigh
        );
    }
    if (realizedSurfaceEnergyLow != 0.0) {
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereRadiatedHigh,
            cumulativeTopOfAtmosphereRadiatedLow,
            -realizedSurfaceEnergyLow
        );
    }
    if (appliedLowerLayerEnthalpyDelta != 0.0) {
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereRadiatedHigh,
            cumulativeTopOfAtmosphereRadiatedLow,
            -appliedLowerLayerEnthalpyDelta
        );
    }
    if (appliedUpperLayerEnthalpyDelta != 0.0) {
        addDoubleSingleFastMathSafe(
            cumulativeTopOfAtmosphereRadiatedHigh,
            cumulativeTopOfAtmosphereRadiatedLow,
            -appliedUpperLayerEnthalpyDelta
        );
    }
    return requestedTopOfAtmosphereAbsorbedSolarJoules;
}
