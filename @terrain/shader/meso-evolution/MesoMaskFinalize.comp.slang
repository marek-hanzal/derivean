// Finalization compute pass for MesoSurfaceEvolutionPipeline:
// Packs 2048x2048 primaryPhysicalMasksTexture (bedrockExposure, talusDeposit, alluvialSediment, waterFlowAccumulation),
// secondaryPhysicalMasksTexture (standingWaterDepth, aeolianSand, structuralSharpness, bedrockHardness),
// tertiaryPhysicalMasksTexture (effusiveDeposit, tephraFallout, dissolutionCavity, massWastingAndWeathering),
// legacyMacroMasksTexture (compatible 4-channel occlusion/quadtree mask), and smooth continuous non-kinked FP32
// waterSurfaceElevationTexture (water plane/grade everywhere when wet, 0.0 when dry). Strictly <= 250 lines.

#include "meso-evolution/MesoTectonicReliefPrimitives.slang"

#ifdef DERIVEAN_DXIL
Sampler2D finalElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D finalFlowTexture : register(t1, space0) : register(s1, space0);
Sampler2D finalSurfaceMaterialTexture : register(t2, space0) : register(s2, space0);
Sampler2D seedMasksTexture : register(t3, space0) : register(s3, space0);
Sampler2D seedElevationTexture : register(t4, space0) : register(s4, space0);
Sampler2D finalExtendedStateTexture : register(t5, space0) : register(s5, space0);
WTexture2D<float4> primaryPhysicalMasksTexture : register(u0, space1);
WTexture2D<float4> secondaryPhysicalMasksTexture : register(u1, space1);
WTexture2D<float4> legacyMacroMasksTexture : register(u2, space1);
WTexture2D<float> waterSurfaceElevationTexture : register(u3, space1);
WTexture2D<float4> tertiaryPhysicalMasksTexture : register(u4, space1);
ConstantBuffer<MesoMaskFinalizeUniforms> finalizeUniforms : register(b0, space2);
#else
ConstantBuffer<MesoMaskFinalizeUniforms> finalizeUniforms;
Sampler2D finalElevationTexture;
Sampler2D finalFlowTexture;
Sampler2D finalSurfaceMaterialTexture;
Sampler2D seedMasksTexture;
Sampler2D seedElevationTexture;
Sampler2D finalExtendedStateTexture;
WTexture2D<float4> primaryPhysicalMasksTexture;
WTexture2D<float4> secondaryPhysicalMasksTexture;
WTexture2D<float4> legacyMacroMasksTexture;
WTexture2D<float> waterSurfaceElevationTexture;
WTexture2D<float4> tertiaryPhysicalMasksTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint gridDimension = finalizeUniforms.gridDimensionRegimeSeedAndFlags.x;
    if (threadIdentifier.x >= gridDimension || threadIdentifier.y >= gridDimension) {
        return;
    }

    const int2 texelCoordinate = int2(threadIdentifier.xy);
    const uint preserveMode = finalizeUniforms.gridDimensionRegimeSeedAndFlags.y;
    const uint seedSalt = finalizeUniforms.gridDimensionRegimeSeedAndFlags.z;
    const uint flags = finalizeUniforms.gridDimensionRegimeSeedAndFlags.w;
    const bool hasFlowData = ((flags & 8u) != 0u);
    const bool hasExtendedState = ((flags & 16u) != 0u);
    const bool writeLegacyMacroMasks = ((flags & 32u) != 0u);

    const float elevationMeters = sampleGridTexelNearest(finalElevationTexture, texelCoordinate, gridDimension).x;
    const float4 flowState =
        hasFlowData ? sampleGridTexelNearest(finalFlowTexture, texelCoordinate, gridDimension) : float4(0.0, 0.0, 0.0, 0.0);
    const float4 seedMasks = sampleGridTexelNearest(seedMasksTexture, texelCoordinate, gridDimension);

    // Preserved external-seed relief sculpture regimes (1..4): produce bit-identical legacy masks and untouched FP32
    // elevation so all 4 approved relief sculptures have ZERO regression!
    if (preserveMode != mesoHydraulicModeGeneralRecipe) {
        const float erosionBoost = saturate(flowState.z / 36.0);
        const float depositionBlanket = saturate(flowState.w / 22.0);
        const float updatedRockExposure = saturate(seedMasks.x + erosionBoost * 0.38 - depositionBlanket * 0.44);
        const float updatedSharpness = saturate(seedMasks.y + erosionBoost * 0.30 - depositionBlanket * 0.26);
        const float updatedIncision =
            saturate(max(seedMasks.z, erosionBoost * 0.85) * (1.0 - depositionBlanket * 0.55));
        const float flowAccumulation = saturate(log2(1.0 + max(flowState.x, 0.0) * 6.0) * 0.25);

        primaryPhysicalMasksTexture.Store(
            threadIdentifier.xy,
            float4(updatedRockExposure, depositionBlanket * 0.75, depositionBlanket * 0.25, flowAccumulation));
        secondaryPhysicalMasksTexture.Store(
            threadIdentifier.xy, float4(0.0, 0.0, updatedSharpness, updatedRockExposure));
        if (writeLegacyMacroMasks) {
            legacyMacroMasksTexture.Store(
                threadIdentifier.xy, float4(updatedRockExposure, updatedSharpness, updatedIncision, seedMasks.w));
        }
        waterSurfaceElevationTexture.Store(threadIdentifier.xy, 0.0);
        tertiaryPhysicalMasksTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    // General 100% data-driven recipe mode.
    const float domainSpanMeters = finalizeUniforms.domainAndWaterSurface.x;
    const float standingWaterDatumMeters = finalizeUniforms.domainAndWaterSurface.y;
    const float channelWaterGradeSlope = finalizeUniforms.domainAndWaterSurface.z;
    const float meanderAmplitudeMeters = finalizeUniforms.domainAndWaterSurface.w;
    const float channelWidthMeters = finalizeUniforms.troughAndShelfGeometry.x;
    const float shelfTransitionSouth = finalizeUniforms.troughAndShelfGeometry.y;
    const float sandNormalizationScale = max(finalizeUniforms.materialNormalizationScales.x, 1.0);
    const float alluvialNormalizationScale = max(finalizeUniforms.materialNormalizationScales.y, 1.0);
    const float talusNormalizationScale = max(finalizeUniforms.materialNormalizationScales.z, 1.0);

    const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
        threadIdentifier.xy, gridDimension, domainSpanMeters, finalizeUniforms.worldOriginAndPlanetaryFlags.xy);
    const float4 materialState = sampleGridTexelNearest(finalSurfaceMaterialTexture, texelCoordinate, gridDimension);
    const float seedElevationMeters = sampleGridTexelNearest(seedElevationTexture, texelCoordinate, gridDimension).x;

    const float cellSpacingMeters = domainSpanMeters / max(float(gridDimension - 1u), 1.0);
    const float eastElevation = sampleGridTexelNearest(finalElevationTexture, texelCoordinate + int2(1, 0), gridDimension).x;
    const float westElevation = sampleGridTexelNearest(finalElevationTexture, texelCoordinate + int2(-1, 0), gridDimension).x;
    const float southElevation = sampleGridTexelNearest(finalElevationTexture, texelCoordinate + int2(0, 1), gridDimension).x;
    const float northElevation = sampleGridTexelNearest(finalElevationTexture, texelCoordinate + int2(0, -1), gridDimension).x;
    const float localSlopeMagnitude =
        length(float2(eastElevation - westElevation, southElevation - northElevation)) / max(2.0 * cellSpacingMeters, 1.0);
    const float localCurvature =
        abs(elevationMeters - 0.25 * (eastElevation + westElevation + southElevation + northElevation)) /
        max(cellSpacingMeters, 1.0);

    // Compute smooth continuous non-kinked FP32 water surface elevation everywhere (never clamped or pulled by cliffs).
    const float waterSurfaceElevationMeters = evaluateSmoothHydraulicGradeMeters(
        domainHorizontalMeters, standingWaterDatumMeters, channelWaterGradeSlope, shelfTransitionSouth,
        channelWidthMeters, meanderAmplitudeMeters, seedSalt);
    const float standingWaterDepthMeters =
        (standingWaterDatumMeters > 0.0) ? max(waterSurfaceElevationMeters - elevationMeters, 0.0) : 0.0;

    const float bedrockHardness = saturate(materialState.x);
    const float aeolianSandMask = saturate(materialState.y / sandNormalizationScale);
    const float alluvialSedimentMask = saturate((materialState.z + flowState.w * 0.45) / alluvialNormalizationScale);
    const float talusDepositMask = saturate(materialState.w / talusNormalizationScale);
    const float netErosionMeters = max(seedElevationMeters - elevationMeters, 0.0) + flowState.z;
    const float waterFlowAccumulation =
        saturate(log2(1.0 + max(flowState.x, 0.0) * 8.0 + max(standingWaterDepthMeters, 0.0) * 0.5) * 0.22);

    const float4 extendedState =
        hasExtendedState ? sampleGridTexelNearest(finalExtendedStateTexture, texelCoordinate, gridDimension)
                         : float4(0.0, 0.0, 0.0, 0.0);
    const float effusiveDepositMask =
        hasExtendedState ? saturate(extendedState.x / max(finalizeUniforms.extendedNormalizationScales.x, 1.0)) : 0.0;
    const float tephraFalloutMask =
        hasExtendedState ? saturate(extendedState.y / max(finalizeUniforms.extendedNormalizationScales.y, 1.0)) : 0.0;
    const float dissolutionCavityMask =
        hasExtendedState ? saturate(extendedState.z / max(finalizeUniforms.extendedNormalizationScales.z, 1.0)) : 0.0;
    const float massWastingAndWeatheringMask =
        hasExtendedState ? saturate(extendedState.w / max(finalizeUniforms.extendedNormalizationScales.w, 1.0)) : 0.0;

    const float coverBlanket =
        saturate(aeolianSandMask * 0.92 + alluvialSedimentMask * 0.72 + talusDepositMask * 0.65 +
                 tephraFalloutMask * 0.68);
    const float bedrockExposure = saturate(
        (smoothstep(0.20, 0.68, localSlopeMagnitude) * 0.72 + bedrockHardness * 0.42 +
         saturate(netErosionMeters / 38.0) * 0.35 + effusiveDepositMask * 0.32) *
        (1.0 - coverBlanket * 0.85));
    const float structuralSharpness = saturate(
        max(seedMasks.y * 0.75, smoothstep(0.32, 0.85, localSlopeMagnitude) * 0.85 +
                                    smoothstep(0.025, 0.12, localCurvature) * 0.65 +
                                    max(effusiveDepositMask, max(dissolutionCavityMask, massWastingAndWeatheringMask)) *
                                        0.30) *
        (1.0 - tephraFalloutMask * 0.35) * (1.0 - smoothstep(0.05, 0.5, standingWaterDepthMeters)));
    const float incisionMask = saturate(
        max(flowState.z / 30.0, smoothstep(0.02, 0.22, waterFlowAccumulation) * (1.0 - alluvialSedimentMask * 0.45)) *
        (1.0 - smoothstep(0.05, 0.5, standingWaterDepthMeters)));

    primaryPhysicalMasksTexture.Store(
        threadIdentifier.xy, float4(bedrockExposure, talusDepositMask, alluvialSedimentMask, waterFlowAccumulation));
    secondaryPhysicalMasksTexture.Store(
        threadIdentifier.xy, float4(standingWaterDepthMeters, aeolianSandMask, structuralSharpness, bedrockHardness));
    tertiaryPhysicalMasksTexture.Store(
        threadIdentifier.xy,
        float4(effusiveDepositMask, tephraFalloutMask, dissolutionCavityMask, massWastingAndWeatheringMask));
    if (writeLegacyMacroMasks) {
        legacyMacroMasksTexture.Store(
            threadIdentifier.xy,
            float4(bedrockExposure, structuralSharpness, incisionMask, saturate(localSlopeMagnitude * 0.5)));
    }
    waterSurfaceElevationTexture.Store(threadIdentifier.xy,
                                       (standingWaterDatumMeters > 0.0) ? waterSurfaceElevationMeters : 0.0);
}
