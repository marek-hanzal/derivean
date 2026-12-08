#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"
#include "simulation/atmosphere/AtmosphereGeopotentialAccounting.slang"
#include "simulation/atmosphere/AtmosphereWellBalancedFlux.slang"
#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"
#include "simulation/math/CoriolisRotation.slang"

// Applies implicit Garratt (1992) turbulent surface + orographic drag to the lower layer and
// optional Rayleigh damping to the upper layer (quasi-frictionless when timescale <= 0).
void applyAtmosphereDragDampingGpu(
    PlanetAtmosphereDynamicsUniforms dynamicsUniforms, PlanetAtmosphereUniforms atmosphereUniforms,
    float lowerMass, float upperMass, float2 lowerTotalEnergyDoubleSingle, float surfaceElevationMeters,
    inout float3 lowerMomentum, inout float3 upperMomentum
) {
    const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float minimumSurfaceWindSpeed = max(atmosphereUniforms.atmosphereOpticalParameters.w, 0.0);
    const float minimumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    const float surfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);
    const float minimumMassRegularization = max(dynamicsUniforms.numericalStabilityParameters.y, 1.0e-6);

    if (lowerMass > 0.0 && specificHeatCapacity > 0.0) {
        const float effectiveLowerMass = max(lowerMass, minimumMassRegularization);
        const float lowerWindSpeed = length(lowerMomentum) / effectiveLowerMass;
        const float effectiveWindSpeed =
            sqrt(lowerWindSpeed * lowerWindSpeed + minimumSurfaceWindSpeed * minimumSurfaceWindSpeed);
        const float estimatedLowerTemperature = max(
            ((lowerTotalEnergyDoubleSingle.x + lowerTotalEnergyDoubleSingle.y) -
             0.5 * dot(lowerMomentum, lowerMomentum) / lowerMass) / (lowerMass * specificHeatCapacity),
            max(minimumAtmosphereTemperature, 1.0)
        );
        const float nearSurfaceAirDensity = computeAtmosphereNearSurfaceAirDensityGpu(
            lowerMass, upperMass, surfaceGravity, specificGasConstant, estimatedLowerTemperature, minimumAtmosphereTemperature
        );
        const float surfaceDragCoefficient = max(dynamicsUniforms.dragAndOrographyParameters.x, 0.0);
        const float orographicDragCoefficient = max(dynamicsUniforms.dragAndOrographyParameters.y, 0.0);
        const float orographicScaleHeightMeters = dynamicsUniforms.dragAndOrographyParameters.z;
        const float surfaceElevationAboveDatum =
            max(0.0, surfaceElevationMeters - dynamicsUniforms.dragAndOrographyParameters.w);
        const float surfaceDragRate = (nearSurfaceAirDensity * surfaceDragCoefficient * effectiveWindSpeed) / effectiveLowerMass;
        const float orographicDragRate = (orographicScaleHeightMeters > 0.0)
            ? ((nearSurfaceAirDensity * orographicDragCoefficient * effectiveWindSpeed / effectiveLowerMass) *
               (surfaceElevationAboveDatum / orographicScaleHeightMeters))
            : 0.0;
        lowerMomentum /= (1.0 + substepDeltaSeconds * (surfaceDragRate + orographicDragRate));
    }

    const float upperRayleighTimescaleSeconds = dynamicsUniforms.verticalExchangeParameters.w;
    if (upperMass > 0.0 && upperRayleighTimescaleSeconds > 0.0) {
        upperMomentum /= (1.0 + substepDeltaSeconds / upperRayleighTimescaleSeconds);
    }
}

// Computes conservative vertical air mass overturning transfer deltaMassLowerToUpper [kg/m^2] in 48-bit
// double-single so resting hydrostatic columns have zero vertical drift and tracer exchange shares
// the exact same vertical air transfer (#384, #385).
float computeAtmosphereVerticalOverturningMassTransferGpu(
    PlanetAtmosphereDynamicsUniforms dynamicsUniforms, float2 lowerMassDoubleSingle, float2 upperMassDoubleSingle
) {
    const float lowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
    const float upperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
    const float verticalMassTimescaleSeconds = dynamicsUniforms.verticalExchangeParameters.y;
    if ((lowerMass <= 0.0 && upperMass <= 0.0) || verticalMassTimescaleSeconds <= 0.0 || dynamicsUniforms.substepDeltaSeconds <= 0.0) {
        return 0.0;
    }
    const float targetLowerFraction = clamp(dynamicsUniforms.verticalExchangeParameters.x, 0.01, 0.99);
    const float2 massExcessDoubleSingle = subtractDoubleSinglePairGpu(
        multiplyDoubleSinglePairGpu(float2(1.0 - targetLowerFraction, 0.0), lowerMassDoubleSingle),
        multiplyDoubleSinglePairGpu(float2(targetLowerFraction, 0.0), upperMassDoubleSingle)
    );
    const float relaxationFraction = computeOneMinusExpMinusXGpu(dynamicsUniforms.substepDeltaSeconds / verticalMassTimescaleSeconds);
    return clamp(relaxationFraction * (massExcessDoubleSingle.x + massExcessDoubleSingle.y), -0.5 * upperMass, 0.5 * lowerMass);
}

// Conservative vertical mass overturning and turbulent momentum shear mixing closing 3D Hadley/Ferrel/polar cells.
// Transfers exact dry-static interface enthalpy s_donor - Phi_12 (c_p*T_1 + R_d*T_1*(f(r) - ln(1+r)) on updraft,
// c_p*T_2 + R_d*T_2 on downdraft; Suarez & Takacs 1995 §2 eq. 9, §3.2 eqs. 16-17).
void applyAtmosphereVerticalExchangeGpu(
    PlanetAtmosphereDynamicsUniforms dynamicsUniforms, PlanetAtmosphereUniforms atmosphereUniforms,
    inout float2 lowerMassDoubleSingle, inout float2 upperMassDoubleSingle,
    inout float2 lowerTotalEnergyDoubleSingle, inout float2 upperTotalEnergyDoubleSingle,
    inout float3 lowerMomentum, inout float3 upperMomentum
) {
    float lowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
    float upperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
    if (lowerMass <= 0.0 && upperMass <= 0.0) {
        return;
    }

    const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    const float minimumMassRegularization = max(dynamicsUniforms.numericalStabilityParameters.y, 1.0e-6);
    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float minimumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    const float deltaMassLowerToUpper = computeAtmosphereVerticalOverturningMassTransferGpu(
        dynamicsUniforms, lowerMassDoubleSingle, upperMassDoubleSingle
    );
    if (deltaMassLowerToUpper != 0.0) {
        const bool updraftLowerToUpper = (deltaMassLowerToUpper > 0.0);
        const float donorFraction = updraftLowerToUpper ? (deltaMassLowerToUpper / lowerMass) : ((-deltaMassLowerToUpper) / upperMass);
        const float3 transferredMomentum = updraftLowerToUpper ? (donorFraction * lowerMomentum) : (-donorFraction * upperMomentum);
        const float donorTotalEnergy = updraftLowerToUpper
            ? (lowerTotalEnergyDoubleSingle.x + lowerTotalEnergyDoubleSingle.y)
            : (upperTotalEnergyDoubleSingle.x + upperTotalEnergyDoubleSingle.y);
        const float donorMass = updraftLowerToUpper ? lowerMass : upperMass;
        const float donorKineticEnergy = updraftLowerToUpper
            ? (0.5 * dot(lowerMomentum, lowerMomentum) / lowerMass)
            : (0.5 * dot(upperMomentum, upperMomentum) / upperMass);
        const float donorThermalEnthalpy = max(0.0, donorTotalEnergy - donorKineticEnergy);
        const float donorTemperature = (specificHeatCapacity > 0.0) ? (donorThermalEnthalpy / (donorMass * specificHeatCapacity)) : 0.0;
        float transferredTotalEnergy = 0.0;
        if (updraftLowerToUpper) {
            const float midpointLowerMass = lowerMass - 0.5 * deltaMassLowerToUpper;
            const float midpointUpperMass = upperMass + 0.5 * deltaMassLowerToUpper;
            const float baroclinicWeight = computeLowerLayerBaroclinicWeightGpu(midpointLowerMass, midpointUpperMass);
            const float interfaceThickness = computeInterfaceGeopotentialThicknessGpu(
                midpointLowerMass, midpointUpperMass, specificGasConstant, donorTemperature
            );
            const float specificThermalTransfer = clamp(
                specificHeatCapacity * donorTemperature + specificGasConstant * donorTemperature * baroclinicWeight - interfaceThickness,
                specificHeatCapacity * minimumAtmosphereTemperature,
                specificHeatCapacity * donorTemperature
            );
            transferredTotalEnergy = deltaMassLowerToUpper * specificThermalTransfer + donorFraction * donorKineticEnergy;
        } else {
            const float transferredMassMagnitude = -deltaMassLowerToUpper;
            const float remainingUpperMass = upperMass - transferredMassMagnitude;
            const float maximumThermalTransfer = max(
                0.0, donorThermalEnthalpy - remainingUpperMass * specificHeatCapacity * minimumAtmosphereTemperature
            );
            const float rawThermalTransfer = transferredMassMagnitude * (specificHeatCapacity + specificGasConstant) * donorTemperature;
            transferredTotalEnergy = -(min(rawThermalTransfer, maximumThermalTransfer) + donorFraction * donorKineticEnergy);
        }
        addDoubleSingleFastMathSafe(lowerMassDoubleSingle.x, lowerMassDoubleSingle.y, -deltaMassLowerToUpper);
        addDoubleSingleFastMathSafe(upperMassDoubleSingle.x, upperMassDoubleSingle.y, deltaMassLowerToUpper);
        addDoubleSingleFastMathSafe(lowerTotalEnergyDoubleSingle.x, lowerTotalEnergyDoubleSingle.y, -transferredTotalEnergy);
        addDoubleSingleFastMathSafe(upperTotalEnergyDoubleSingle.x, upperTotalEnergyDoubleSingle.y, transferredTotalEnergy);
        lowerMomentum -= transferredMomentum;
        upperMomentum += transferredMomentum;
        lowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
        upperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
    }

    const float verticalMomentumTimescaleSeconds = dynamicsUniforms.verticalExchangeParameters.z;
    if (verticalMomentumTimescaleSeconds > 0.0 && lowerMass > 0.0 && upperMass > 0.0) {
        const float lowerKineticBeforeMix = 0.5 * dot(lowerMomentum, lowerMomentum) / lowerMass;
        const float upperKineticBeforeMix = 0.5 * dot(upperMomentum, upperMomentum) / upperMass;
        const float3 lowerVelocity = lowerMomentum / max(lowerMass, minimumMassRegularization);
        const float3 upperVelocity = upperMomentum / max(upperMass, minimumMassRegularization);
        const float harmonicMass = (lowerMass * upperMass) / (lowerMass + upperMass);
        const float mixFraction = computeOneMinusExpMinusXGpu(substepDeltaSeconds / verticalMomentumTimescaleSeconds);
        const float3 deltaMomentumLowerToUpper = mixFraction * harmonicMass * (lowerVelocity - upperVelocity);
        lowerMomentum -= deltaMomentumLowerToUpper;
        upperMomentum += deltaMomentumLowerToUpper;
        const float lowerKineticAfterMix = 0.5 * dot(lowerMomentum, lowerMomentum) / lowerMass;
        const float upperKineticAfterMix = 0.5 * dot(upperMomentum, upperMomentum) / upperMass;
        const float shearDissipationHeat = max(0.0, (lowerKineticBeforeMix + upperKineticBeforeMix) - (lowerKineticAfterMix + upperKineticAfterMix));
        const float totalEnergyShiftLowerToUpper = (upperKineticAfterMix - upperKineticBeforeMix) + 0.5 * shearDissipationHeat;
        if (totalEnergyShiftLowerToUpper != 0.0) {
            addDoubleSingleFastMathSafe(lowerTotalEnergyDoubleSingle.x, lowerTotalEnergyDoubleSingle.y, -totalEnergyShiftLowerToUpper);
            addDoubleSingleFastMathSafe(upperTotalEnergyDoubleSingle.x, upperTotalEnergyDoubleSingle.y, totalEnergyShiftLowerToUpper);
        }
    }
}

// Lawson (1967) integrating-factor SSP-RK2 convex blend U^{n+1} = 0.5 * (exp(dt*C) U^n + U^{**})
// in 48-bit double-single (Shu & Osher 1988; Gottlieb, Shu & Tadmor 2001). Rotating base momentum
// once into the t + dt frame preserves exact Coriolis norm, kinetic energy, and enthalpy positivity.
void blendLawsonStrongStabilityStageTwoGpu(
    PlanetAtmosphereCellState baseState, float3 unitNormal, float coriolisAngleRadians,
    inout float2 lowerMassDoubleSingle, inout float2 upperMassDoubleSingle,
    inout float2 lowerEnthalpyPlusKineticDoubleSingle, inout float2 upperEnthalpyPlusKineticDoubleSingle,
    inout float3 lowerMomentum, inout float3 upperMomentum
) {
    const float2 baseLowerMassDoubleSingle = baseState.layerColumnMassDoubleSingle.xy;
    const float2 baseUpperMassDoubleSingle = baseState.layerColumnMassDoubleSingle.zw;
    const float baseLowerMass = max(0.0, baseLowerMassDoubleSingle.x + baseLowerMassDoubleSingle.y);
    const float baseUpperMass = max(0.0, baseUpperMassDoubleSingle.x + baseUpperMassDoubleSingle.y);
    float3 baseLowerMomentum = (baseLowerMass > 1.0e-12) ? baseState.lowerLayerMomentumAndTemperature.xyz : float3(0.0, 0.0, 0.0);
    float3 baseUpperMomentum = (baseUpperMass > 1.0e-12) ? baseState.upperLayerMomentumAndTemperature.xyz : float3(0.0, 0.0, 0.0);
    float2 baseLowerTotalEnergyDoubleSingle = baseState.layerEnthalpyDoubleSingle.xy;
    float2 baseUpperTotalEnergyDoubleSingle = baseState.layerEnthalpyDoubleSingle.zw;
    if (baseLowerMass > 1.0e-12) {
        addDoubleSingleFastMathSafe(baseLowerTotalEnergyDoubleSingle.x, baseLowerTotalEnergyDoubleSingle.y, 0.5 * dot(baseLowerMomentum, baseLowerMomentum) / baseLowerMass);
    }
    if (baseUpperMass > 1.0e-12) {
        addDoubleSingleFastMathSafe(baseUpperTotalEnergyDoubleSingle.x, baseUpperTotalEnergyDoubleSingle.y, 0.5 * dot(baseUpperMomentum, baseUpperMomentum) / baseUpperMass);
    }
    baseLowerMomentum -= unitNormal * dot(baseLowerMomentum, unitNormal);
    baseUpperMomentum -= unitNormal * dot(baseUpperMomentum, unitNormal);
    if (abs(coriolisAngleRadians) > 0.0) {
        float cosineAngle, sineAngle;
        computeCoriolisRotationCoefficients(coriolisAngleRadians, cosineAngle, sineAngle);
        baseLowerMomentum = cosineAngle * baseLowerMomentum - sineAngle * cross(unitNormal, baseLowerMomentum);
        baseUpperMomentum = cosineAngle * baseUpperMomentum - sineAngle * cross(unitNormal, baseUpperMomentum);
    }
    lowerMassDoubleSingle = scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(baseLowerMassDoubleSingle, lowerMassDoubleSingle), -1);
    upperMassDoubleSingle = scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(baseUpperMassDoubleSingle, upperMassDoubleSingle), -1);
    lowerEnthalpyPlusKineticDoubleSingle = scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(baseLowerTotalEnergyDoubleSingle, lowerEnthalpyPlusKineticDoubleSingle), -1);
    upperEnthalpyPlusKineticDoubleSingle = scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(baseUpperTotalEnergyDoubleSingle, upperEnthalpyPlusKineticDoubleSingle), -1);
    lowerMomentum = 0.5 * (baseLowerMomentum + lowerMomentum);
    upperMomentum = 0.5 * (baseUpperMomentum + upperMomentum);
    lowerMomentum -= unitNormal * dot(lowerMomentum, unitNormal);
    upperMomentum -= unitNormal * dot(upperMomentum, unitNormal);
}

// Recovers 48-bit thermal enthalpy E_new = E_tot_new - K_new with conservative kinetic ceiling so
// T >= minimumTemperature and E_new + K_new == E_tot_new identically (zero phantom energy injection).
void finalizeAtmosphereLayerThermodynamicsGpu(
    float2 layerMassDoubleSingle, float specificHeatCapacity, float minimumAtmosphereTemperature,
    inout float3 layerMomentum, inout float2 layerTotalEnergyDoubleSingle, out float derivedTemperatureKelvinOut
) {
    const float layerMass = max(0.0, layerMassDoubleSingle.x + layerMassDoubleSingle.y);
    if (layerMass <= 1.0e-12 || specificHeatCapacity <= 0.0) {
        layerMomentum = float3(0.0, 0.0, 0.0);
        derivedTemperatureKelvinOut = 0.0;
        return;
    }
    float kineticEnergy = 0.5 * dot(layerMomentum, layerMomentum) / layerMass;
    const float totalEnergyScalar = layerTotalEnergyDoubleSingle.x + layerTotalEnergyDoubleSingle.y;
    const float minimumEnthalpy = layerMass * specificHeatCapacity * minimumAtmosphereTemperature;
    if (totalEnergyScalar - kineticEnergy < minimumEnthalpy && kineticEnergy > 0.0) {
        const float allowedKineticEnergy = max(0.0, totalEnergyScalar - minimumEnthalpy);
        const float momentumScale = sqrt(clamp(allowedKineticEnergy / kineticEnergy, 0.0, 1.0));
        layerMomentum *= momentumScale;
        kineticEnergy = 0.5 * dot(layerMomentum, layerMomentum) / layerMass;
    }
    if (kineticEnergy > 0.0) {
        addDoubleSingleFastMathSafe(layerTotalEnergyDoubleSingle.x, layerTotalEnergyDoubleSingle.y, -kineticEnergy);
    }
    const float2 derivedTemperatureDoubleSingle = divideDoubleSinglePairGpu(
        layerTotalEnergyDoubleSingle, multiplyDoubleSinglePairGpu(layerMassDoubleSingle, float2(specificHeatCapacity, 0.0))
    );
    derivedTemperatureKelvinOut = max(derivedTemperatureDoubleSingle.x + derivedTemperatureDoubleSingle.y, 0.0);
}
