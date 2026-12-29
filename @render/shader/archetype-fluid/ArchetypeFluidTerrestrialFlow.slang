// Chanson (1993, 2002) slope- and velocity-driven C2-quintic aerated whitewater streaks & plunge-pool bubble foam,
// and data-driven Pope & Fry (1997) mineral-water column radiance for terrestrial fluid channels.
// References: Vlachos (2010); Chanson (1993); Chanson & Toombes (2002); Koepke (1984); Pope & Fry (1997)
// (docs/credits.md).
#pragma once

#include "archetype-fluid/ArchetypeFluidTerrestrialAdvection.slang"
#include "archetype-fluid/ArchetypeFluidWaterFoam.slang"

struct TerrestrialWhitewaterSample {
    float foamCoverage;
    float3 foamAlbedoRgb;
};

float evaluateAdvectedWhitewaterLayer(
    uint2 globalVoxelCell, float2 localVoxelFraction, float metersPerVoxelCell, float2 baseShiftMeters,
    float2 flowDirectionUnit, float streakSpanMeters, float mediumDetailWeight, float fineDetailWeight,
    out float bubbleLaceOut
) {
    const float2 upstreamOffset = flowDirectionUnit * streakSpanMeters;
    const float broadCenter = evaluateTerrestrialAdvectedQuinticScalar(
        globalVoxelCell, localVoxelFraction, 4u, metersPerVoxelCell, baseShiftMeters, uint2(577u, 829u));
    const float broadUpstream = evaluateTerrestrialAdvectedQuinticScalar(
        globalVoxelCell, localVoxelFraction, 4u, metersPerVoxelCell, baseShiftMeters + upstreamOffset, uint2(577u, 829u));
    const float broadDownstream = evaluateTerrestrialAdvectedQuinticScalar(
        globalVoxelCell, localVoxelFraction, 4u, metersPerVoxelCell, baseShiftMeters - upstreamOffset, uint2(577u, 829u));
    float combinedStreak = saturate(0.50 + 0.85 * (0.44 * broadCenter + 0.28 * broadUpstream + 0.28 * broadDownstream));
    bubbleLaceOut = saturate(0.50 + 0.80 * broadCenter);

    if (mediumDetailWeight > 1.0e-3) {
        const float2 mediumOffset = flowDirectionUnit * (0.52 * streakSpanMeters);
        const float mediumCenter = evaluateTerrestrialAdvectedQuinticScalar(
            globalVoxelCell, localVoxelFraction, 2u, metersPerVoxelCell, baseShiftMeters, uint2(1429u, 3253u));
        const float mediumUpstream = evaluateTerrestrialAdvectedQuinticScalar(
            globalVoxelCell, localVoxelFraction, 2u, metersPerVoxelCell, baseShiftMeters + mediumOffset, uint2(1429u, 3253u));
        const float mediumStreak = saturate(0.50 + 0.90 * (0.54 * mediumCenter + 0.46 * mediumUpstream));
        const float mediumBubble = saturate(0.50 + 0.90 * mediumCenter);
        combinedStreak = lerp(combinedStreak, saturate(0.52 * combinedStreak + 0.56 * mediumStreak), mediumDetailWeight);
        bubbleLaceOut = lerp(bubbleLaceOut, saturate(0.45 * bubbleLaceOut + 0.62 * mediumBubble), mediumDetailWeight);
    }
    if (fineDetailWeight > 1.0e-3) {
        const float fineBubble = saturate(
            0.50 + 0.95 * evaluateTerrestrialAdvectedQuinticScalar(
                              globalVoxelCell, localVoxelFraction, 0u, metersPerVoxelCell, baseShiftMeters * 0.85,
                              uint2(6143u, 8191u)));
        combinedStreak = lerp(combinedStreak, saturate(combinedStreak * (0.72 + 0.42 * fineBubble) + 0.08 * fineBubble),
                              fineDetailWeight);
        bubbleLaceOut = lerp(bubbleLaceOut, saturate(bubbleLaceOut * (0.58 + 0.64 * fineBubble)), fineDetailWeight);
    }
    return combinedStreak;
}

// Evaluates steep-chute aerated waterfall streaks and turbulent plunge-pool/rapid bubble foam (Chanson 1993, 2002;
// Vlachos 2010 dual-phase advection; Koepke 1984 foam optics).
TerrestrialWhitewaterSample evaluateTerrestrialCascadeWhitewater(
    float fluidPresence, float surfaceSlopeCosine, float flowSpeedMetersPerSecond, float terrestrialAerationHint,
    uint3 surfaceGrid, float2 chartPositionMeters, float metersPerVoxelCell, float eyeDistanceMeters,
    float elapsedFlowSeconds, float2 flowDirectionChartUnit
) {
    TerrestrialWhitewaterSample result;
    result.foamCoverage = 0.0;
    result.foamAlbedoRgb = float3(0.76, 0.82, 0.85);

    const float presenceGate = smoothstep(0.38, 0.88, fluidPresence);
    const float slopeAeration = (1.0 - smoothstep(0.68, 0.89, surfaceSlopeCosine)) * presenceGate;
    const float velocityAeration = smoothstep(2.05, 3.80, flowSpeedMetersPerSecond) * presenceGate;
    const float plungeAeration = saturate(terrestrialAerationHint) * smoothstep(0.18, 0.65, fluidPresence);
    const float aerationDrive = saturate(max(max(slopeAeration, velocityAeration), plungeAeration));
    if (aerationDrive <= 1.0e-4) {
        return result;
    }

    const float broadFoamWeight = 1.0 - smoothstep(520.0, 1250.0, eyeDistanceMeters);
    const float mediumFoamWeight = 1.0 - smoothstep(140.0, 420.0, eyeDistanceMeters);
    const float fineFoamWeight = 1.0 - smoothstep(26.0, 88.0, eyeDistanceMeters);
    float streakSignal = 0.56;
    float bubbleSignal = 0.48;
    if (broadFoamWeight > 1.0e-3) {
        const float safeMetersPerCell = max(metersPerVoxelCell, 1.0e-4);
        const float flowPeriodSeconds = lerp(2.2, 1.35, saturate(max(slopeAeration, velocityAeration)));
        const TerrestrialFlowPhaseState phase = evaluateTerrestrialFlowPhaseState(
            surfaceGrid.xy, chartPositionMeters, safeMetersPerCell, elapsedFlowSeconds, flowPeriodSeconds,
            flowDirectionChartUnit, 0.45, flowSpeedMetersPerSecond, uint2(0x50000000u, 0x50000000u));
        const float streakSpanMeters = lerp(0.55, 1.35, saturate(max(slopeAeration, velocityAeration)));

        float bubbleZero = 0.5;
        float bubbleOne = 0.5;
        const float streakZero = evaluateAdvectedWhitewaterLayer(
            phase.globalVoxelCell, phase.localVoxelFraction, safeMetersPerCell, phase.shiftZero, phase.flowUnit,
            streakSpanMeters, mediumFoamWeight, fineFoamWeight, bubbleZero);
        const float streakOne = evaluateAdvectedWhitewaterLayer(
            phase.globalVoxelCell, phase.localVoxelFraction, safeMetersPerCell, phase.shiftOne, phase.flowUnit,
            streakSpanMeters, mediumFoamWeight, fineFoamWeight, bubbleOne);
        streakSignal = lerp(0.56, lerp(streakZero, streakOne, phase.phaseBlend), broadFoamWeight);
        bubbleSignal = lerp(0.48, lerp(bubbleZero, bubbleOne, phase.phaseBlend), broadFoamWeight);
    }

    const float chuteWeight = saturate(max(slopeAeration, 0.72 * velocityAeration));
    const float structuredFoamPattern = lerp(bubbleSignal, max(streakSignal, 0.75 * bubbleSignal), chuteWeight);
    const float coverageThreshold = lerp(0.68, 0.16, aerationDrive);
    const float coveragePattern =
        smoothstep(coverageThreshold - 0.18, coverageThreshold + 0.24, structuredFoamPattern);
    const float minimumChuteSheen = 0.54 * slopeAeration * saturate(0.40 + 0.60 * streakSignal);
    result.foamCoverage = saturate(max(aerationDrive * coveragePattern * 0.92, minimumChuteSheen));
    const float frothIntensity = saturate(0.35 * aerationDrive + 0.40 * structuredFoamPattern + 0.35 * slopeAeration);
    result.foamAlbedoRgb = lerp(float3(0.52, 0.72, 0.76), float3(0.78, 0.84, 0.86), frothIntensity);
    return result;
}

float3 evaluateCustomSpectrumWaterColumnRadiance(
    float resolvedDepthMeters, float3 absorptionCoefficientPerMeter, float3 fluidNormalUnit, float3 viewDirectionUnit,
    float effectiveRefractedLightCosine, float surfaceEntryTransmission, float3 unrefractedSeabedLinearRadianceRgb,
    float3 totalSubsurfaceIrradianceRgb, bool isTerrestrialChannelFlow
) {
    const float customOpticalPathMeters =
        min(resolvedDepthMeters * (1.0 / max(dot(fluidNormalUnit, viewDirectionUnit), 0.35) +
                                   1.0 / max(effectiveRefractedLightCosine, 0.66)),
            2.0e4);
    const float3 customDepthTransmittance = exp(-absorptionCoefficientPerMeter * customOpticalPathMeters);
    const float3 spectralMineralScatterAlbedo =
        exp(-absorptionCoefficientPerMeter * 2.2) * (isTerrestrialChannelFlow ? 0.145 : 0.085);
    const float3 volumeScatterAlbedo = lerp(
        spectralMineralScatterAlbedo, deepOceanVolumeScatterAlbedoRgb, 1.0 - exp(-resolvedDepthMeters / 28.0));
    return customDepthTransmittance * unrefractedSeabedLinearRadianceRgb * surfaceEntryTransmission +
           (float3(1.0, 1.0, 1.0) - customDepthTransmittance) * (volumeScatterAlbedo * totalSubsurfaceIrradianceRgb);
}
