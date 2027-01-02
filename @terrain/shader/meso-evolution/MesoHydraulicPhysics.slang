// Shared rock resistance, critical-angle thermal repose, Holmgren/Quinn stream-power incision, alluvial floodplain &
// base-level delta deposition, and multi-scale downsample/upsample transitions for MesoHydraulicAndThermal.comp.slang.
// Builds on Musgrave et al. (1989), Quinn et al. (1991), Holmgren (1994), Stock & Montgomery (1999), Whipple & Tucker
// (1999), Montgomery & Dietrich (1988), Davy & Lague (2009), and Braun & Willett (2013). Strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "meso-evolution/MesoHydraulicParameters.slang"

float evaluateLegacyBedrockResistanceOffset(int2 texelCoordinate, uint gridDimension, float domainSpanMeters,
                                            float elevationMeters, uint preserveMode) {
    if (preserveMode == mesoHydraulicModeSteppedBlock) {
        return 0.0;
    }
    const float inverseSpan = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 clampedTexel =
        clamp(float2(texelCoordinate), float2(0.0, 0.0), float2(gridDimension - 1u, gridDimension - 1u));
    const float2 domainMeters = gridNormalizedToDomainHorizontal(clampedTexel * inverseSpan, domainSpanMeters);
    const float3 fabricSignals = evaluateObliqueBedrockFabricSignals(domainMeters, elevationMeters, 0.15, 2.0);
    const float resistantRibWeight =
        smoothstep(0.42, 0.78, saturate((fabricSignals.x * 0.62 + fabricSignals.y * 0.38) * 0.5 + 0.5));
    const float reliefActivation = smoothstep(85.0, 260.0, elevationMeters);
    const float rawOffset = (resistantRibWeight * 0.46 - fabricSignals.z * 0.30) * reliefActivation;
    if (preserveMode == mesoHydraulicModeDiffusiveUpland) {
        return rawOffset * 0.60;
    }
    if (preserveMode == mesoHydraulicModeConcentricRimCone) {
        return rawOffset * 0.42;
    }
    return rawOffset;
}

float resolveMesoRockResistance(int2 texelCoordinate, uint gridDimension, float domainSpanMeters, float elevationMeters,
                                float4 seedMaskSample, float4 surfaceMaterialSample,
                                MesoHydraulicResolvedParameters parameters, uint preserveMode) {
    if (preserveMode == mesoHydraulicModeGeneralRecipe) {
        return clamp(surfaceMaterialSample.x, 0.04, 0.98);
    }
    if (preserveMode == mesoHydraulicModeSteppedBlock) {
        return clamp(max(seedMaskSample.x, seedMaskSample.y) * parameters.caprockResistanceWeight, 0.02, 0.99);
    }
    if (preserveMode == mesoHydraulicModeConcentricRimCone) {
        const float structuralShield = saturate(seedMaskSample.y * parameters.caprockResistanceWeight +
                                                seedMaskSample.x * 0.20 - seedMaskSample.z * 0.18);
        const float bedrockOffset =
            evaluateLegacyBedrockResistanceOffset(texelCoordinate, gridDimension, domainSpanMeters, elevationMeters,
                                                  preserveMode) *
            (1.0 - saturate(seedMaskSample.y * 1.25));
        return clamp(structuralShield + bedrockOffset, 0.02, 0.99);
    }
    const float baseResistance =
        saturate(max(seedMaskSample.x, seedMaskSample.y * 0.88) * parameters.caprockResistanceWeight);
    const float bedrockOffset = evaluateLegacyBedrockResistanceOffset(
        texelCoordinate, gridDimension, domainSpanMeters, elevationMeters, preserveMode);
    return clamp(baseResistance + bedrockOffset, 0.02, 0.80);
}

float resolveMesoThermalCriticalSlope(MesoHydraulicResolvedParameters parameters, uint preserveMode,
                                      float centerResistance, float neighborResistance, float heightDifferenceMeters) {
    const bool usesSymmetricShield = (preserveMode == mesoHydraulicModeSteppedBlock) ||
                                     (preserveMode == mesoHydraulicModeConcentricRimCone) ||
                                     (preserveMode == mesoHydraulicModeGeneralRecipe &&
                                      parameters.competentRockSlopeThreshold > 3.5);
    const float effectiveResistance =
        usesSymmetricShield ? max(centerResistance, neighborResistance)
                            : (heightDifferenceMeters >= 0.0 ? centerResistance : neighborResistance);
    return lerp(parameters.looseTalusSlopeThreshold, parameters.competentRockSlopeThreshold, effectiveResistance);
}

void computeMesoErosionAndDepositionMeters(MesoHydraulicResolvedParameters parameters, uint preserveMode,
                                           float cellSpacingMeters, float hydraulicWeight, float dischargeMeters,
                                           float localSlopeMagnitude, float localConcavityNormalized,
                                           float centerResistance, float arrivedSediment, float centerHeight,
                                           float lowestNeighborHeight, float highestNeighborHeight,
                                           float averageNeighborElevation, float piedmontAndTerraceWeight,
                                           bool isPlanetarySeed, out float erodedMetersOut,
                                           out float depositedMetersOut, out float alluvialDeltaOut) {
    erodedMetersOut = 0.0;
    depositedMetersOut = 0.0;
    alluvialDeltaOut = 0.0;
    if (hydraulicWeight <= 1.0e-4) {
        return;
    }

    const float slopeErosionGate =
        smoothstep(parameters.erosionSlopeGateLow, parameters.erosionSlopeGateHigh, localSlopeMagnitude);
    const float uphillWallSlope = max(highestNeighborHeight - centerHeight, 0.0) / max(cellSpacingMeters, 1.0);
    const bool isGeneralRecipe = (preserveMode == mesoHydraulicModeGeneralRecipe);
    const bool isSteppedBlock = (preserveMode == mesoHydraulicModeSteppedBlock);
    const bool isDendritic = (preserveMode == mesoHydraulicModeDendriticCrest);
    const bool isUpland = (preserveMode == mesoHydraulicModeDiffusiveUpland);
    const bool isRimCone = (preserveMode == mesoHydraulicModeConcentricRimCone);

    const float rimConvexGuard =
        (1.0 - smoothstep(0.010, 0.048, -localConcavityNormalized) * smoothstep(0.35, 0.72, centerResistance)) *
        (1.0 - smoothstep(0.84, 0.96, centerResistance));
    const float concavityErosionGuard =
        isSteppedBlock
            ? ((1.0 - smoothstep(0.008, 0.055, localConcavityNormalized)) *
               (1.0 - smoothstep(0.004, 0.036, -localConcavityNormalized)) *
               (1.0 - smoothstep(0.46, 0.88, uphillWallSlope)) *
               (1.0 - smoothstep(0.26, 0.58, centerResistance)) * smoothstep(78.0, 148.0, centerHeight) *
               (1.0 - smoothstep(0.68, 0.96, localSlopeMagnitude)))
            : ((1.0 - smoothstep(0.055, 0.18, localConcavityNormalized)) * (isRimCone ? rimConvexGuard : 1.0));
    const float channelizationGate =
        isDendritic
            ? lerp(0.05, 1.0, smoothstep(0.22, 0.95, dischargeMeters))
            : (isUpland ? lerp(0.04, 1.0, smoothstep(0.30, 1.10, dischargeMeters))
                        : (isRimCone ? lerp(0.06, 1.0, smoothstep(0.24, 0.95, dischargeMeters))
                                     : lerp(0.10, 1.0, smoothstep(0.14, 0.75, dischargeMeters))));
    const float lowerFlankCalmFactor =
        (isDendritic || isUpland) ? lerp(0.84, 1.0, smoothstep(140.0, 520.0, centerHeight))
                                  : (isRimCone ? lerp(0.86, 1.0, smoothstep(130.0, 480.0, centerHeight)) : 1.0);
    const float erodibilityExponent =
        isDendritic ? 1.60 : (isUpland ? 1.30 : (isRimCone ? 2.15 : 1.35));
    const float erodibilityFactor =
        evaluateSafeMesoNonNegativePower(saturate(1.0 - centerResistance), erodibilityExponent);

    // Subaqueous base-level damping: entering standing water collapses flow velocity and triggers delta deposition.
    const float baseLevelTransportFactor =
        (isGeneralRecipe && parameters.channelBaseLevelMeters > 1.0)
            ? smoothstep(parameters.channelBaseLevelMeters - 4.0, parameters.channelBaseLevelMeters + 26.0, centerHeight)
            : 1.0;

    const float streamPowerMeters =
        parameters.incisionCoefficient * hydraulicWeight * channelizationGate * lowerFlankCalmFactor *
        baseLevelTransportFactor *
        evaluateSafeMesoNonNegativePower(max(dischargeMeters, 0.0), parameters.dischargeExponent) *
        evaluateSafeMesoNonNegativePower(max(localSlopeMagnitude, 0.01), parameters.slopeExponent);
    const float transportCapacityMeters =
        parameters.transportCapacityCoefficient * hydraulicWeight * baseLevelTransportFactor *
        evaluateSafeMesoNonNegativePower(max(dischargeMeters, 0.0), 0.78) *
        evaluateSafeMesoNonNegativePower(max(localSlopeMagnitude, 0.01), 1.42);

    if (transportCapacityMeters > arrivedSediment && concavityErosionGuard > 0.01) {
        const float loadSuppression = 1.0 - 0.45 * saturate(arrivedSediment / max(transportCapacityMeters, 1.0e-4));
        const float rawErosion =
            streamPowerMeters * erodibilityFactor * slopeErosionGate * concavityErosionGuard * loadSuppression;
        erodedMetersOut = min(rawErosion, min(parameters.maximumStepErosionMeters * hydraulicWeight,
                                              max(centerHeight - lowestNeighborHeight, 0.0) * 0.45));
    } else {
        const bool usesSoftFanProfile = isDendritic || isUpland || isRimCone || isGeneralRecipe;
        const float planetaryPiedmontGain = (isPlanetarySeed && isGeneralRecipe) ? saturate(piedmontAndTerraceWeight) : 0.0;
        const float toeDepositionBoost =
            (1.0 + smoothstep(0.015, 0.11, localConcavityNormalized) * (usesSoftFanProfile ? 0.35 : 0.55)) *
            (1.0 + 0.80 * planetaryPiedmontGain);
        const float regimeDepositionGuard =
            isSteppedBlock
                ? ((1.0 - smoothstep(0.24, 0.55, centerResistance)) * smoothstep(0.10, 0.24, localSlopeMagnitude) *
                   (1.0 - smoothstep(0.004, 0.030, -localConcavityNormalized)))
                : (isRimCone ? ((1.0 - smoothstep(0.45, 0.80, centerResistance)) *
                                (1.0 - smoothstep(0.010, 0.045, -localConcavityNormalized)))
                             : 1.0);
        const float baseFanSlopeGate = usesSoftFanProfile ? (1.0 - smoothstep(0.04, 0.44, localSlopeMagnitude))
                                                          : (1.0 - smoothstep(0.16, 0.42, localSlopeMagnitude));
        const float fanSlopeGate =
            lerp(baseFanSlopeGate, 1.0 - smoothstep(0.08, 0.54, localSlopeMagnitude), planetaryPiedmontGain * 0.65);
        const float baseLevelDeltaBoost =
            (isGeneralRecipe && parameters.channelBaseLevelMeters > 1.0)
                ? (1.0 + 0.85 * (1.0 - baseLevelTransportFactor) *
                             smoothstep(parameters.channelBaseLevelMeters - 18.0, parameters.channelBaseLevelMeters + 6.0,
                                        centerHeight))
                : 1.0;
        const float rawDeposition = parameters.depositionRateCoefficient * fanSlopeGate * regimeDepositionGuard *
                                    toeDepositionBoost * baseLevelDeltaBoost *
                                    max(arrivedSediment - transportCapacityMeters * 0.65, 0.0);
        depositedMetersOut =
            min(arrivedSediment, min(rawDeposition, max(highestNeighborHeight - centerHeight, 0.0) * 0.42 + 0.38));
        if (isGeneralRecipe) {
            alluvialDeltaOut = depositedMetersOut;
        }
    }

    // Universal Transition 3 (River <-> Bank stepped paired fluvial terraces, point-bar gravel & valley planation).
    if (isPlanetarySeed && isGeneralRecipe && piedmontAndTerraceWeight > 0.01) {
        const float dryCorridorGate =
            (parameters.channelBaseLevelMeters > 1.0)
                ? smoothstep(parameters.channelBaseLevelMeters + 1.0, parameters.channelBaseLevelMeters + 14.0,
                             centerHeight)
                : 1.0;
        const float lowSlopeCorridor =
            (1.0 - smoothstep(0.04, 0.20, localSlopeMagnitude)) * saturate(piedmontAndTerraceWeight) * dryCorridorGate;
        const float fineStepScale = (cellSpacingMeters < 12.0) ? 0.22 : 1.0;
        const float valleyPlanationStrength =
            parameters.valleyFlatteningFactor * lowSlopeCorridor * hydraulicWeight * fineStepScale;
        if (valleyPlanationStrength > 1.0e-3) {
            const float planationDelta =
                clamp((averageNeighborElevation - centerHeight) * valleyPlanationStrength * 0.14, -0.32, 0.32);
            const float terracePhaseRadians = (centerHeight / 18.0) * 6.28318530718;
            const float steppedBenchBias =
                sin(terracePhaseRadians) * 0.08 * valleyPlanationStrength * smoothstep(0.02, 0.14, localSlopeMagnitude);
            const float netTerraceAdjustment = planationDelta + steppedBenchBias;
            if (netTerraceAdjustment >= 0.0) {
                depositedMetersOut += netTerraceAdjustment;
            } else {
                erodedMetersOut += min(-netTerraceAdjustment, max(centerHeight - lowestNeighborHeight, 0.0) * 0.35);
            }
            const float pointBarDeposit =
                0.08 * lowSlopeCorridor * smoothstep(0.005, 0.06, localConcavityNormalized) * hydraulicWeight;
            alluvialDeltaOut += pointBarDeposit + max(planationDelta, 0.0) * 0.50;
        }
    }
}
