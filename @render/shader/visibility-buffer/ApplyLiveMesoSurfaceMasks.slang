// Data-driven live Meso heightfield normal/curvature upgrade and 12-channel physical mask coupling for Band B/C
// Visibility Buffer compute resolve. Uses uniform SurfaceMatterOpticalRow lookups and continuous surficial transition
// laws (zero per-material branches, zero named geological entities). Strictly <= 250 lines.
#pragma once

#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/EvaluateSurfaceAnchorSlotCommon.slang"
#include "sparse-sdf/VolumeStackMantle.slang"

// Upgrades Band B/C macro normal & curvature directly from the authoritative 2048x2048 R32_FLOAT Meso heightfield
// and feeds live Meso physical masks into GpuColumnContextCell prior to VolumeStack surficial mantle projection.
void applyLiveMesoElevationAndColumnContext(Sampler2DArray mesoElevationArray, Sampler2DArray mesoPrimaryMasksArray,
                                            Sampler2DArray mesoSecondaryMasksArray,
                                            Sampler2DArray mesoTertiaryMasksArray,
                                            MesoTilePoolUniforms mesoTilePoolUniforms, float2 chartPositionMeters,
                                            float pixelConeRadiusMeters, inout GpuColumnContextCell columnContextInOut,
                                            inout float3 hitChartNormalUnitInOut,
                                            inout float analyticalScaledCurvatureInOut,
                                            out LiveMesoPhysicalMasksSample physicalMasksOut) {
    physicalMasksOut.blendWeight = 0.0;
    physicalMasksOut.primaryMasks = float4(0.0, 0.0, 0.0, 0.0);
    physicalMasksOut.secondaryMasks = float4(0.0, 0.0, 0.0, 0.5);
    physicalMasksOut.tertiaryMasks = float4(0.0, 0.0, 0.0, 0.0);

    const uint columnFlags = (columnContextInOut.packedMetadata >> 24u) & 0xFFu;
    if ((columnFlags & sparseSdfColumnFlagLiveDepositedOverride) != 0u ||
        mesoTilePoolUniforms.blendWidthsSpacingAndActive.w < 0.5) {
        return;
    }

    const float normalStepMeters =
        max(pixelConeRadiusMeters * 1.45, max(mesoTilePoolUniforms.blendWidthsSpacingAndActive.z, 5.5));
    const LiveMesoElevationSample elevationSample = sampleLiveMesoElevationAndNormal(
        mesoElevationArray, mesoTilePoolUniforms, chartPositionMeters, normalStepMeters);
    if (elevationSample.blendWeight <= 1.0e-5) {
        return;
    }

    const float blendWeight = elevationSample.blendWeight;
    // Match GpuTerrainMeshletSampling: preserve exact Band A<->B clipmap normal parity at 150 m (pixelConeRadius ~0.15 m),
    // then transition smoothly to the crisp 2048x2048 R32_FLOAT Meso heightfield normal & curvature on mid-to-far relief!
    const float farMesoNormalGate = smoothstep(0.55, 2.0, pixelConeRadiusMeters);
    const float normalBlendWeight = blendWeight * farMesoNormalGate;
    hitChartNormalUnitInOut = normalize(lerp(hitChartNormalUnitInOut, elevationSample.normalChartUnit, normalBlendWeight));
    analyticalScaledCurvatureInOut =
        lerp(analyticalScaledCurvatureInOut, clamp(elevationSample.curvatureNormalized * 2.4, -1.0, 1.0),
             normalBlendWeight);

    physicalMasksOut = sampleLiveMesoPhysicalMasks(mesoPrimaryMasksArray, mesoSecondaryMasksArray,
                                                   mesoTertiaryMasksArray, mesoTilePoolUniforms, chartPositionMeters);
    const float bedrockExposure = physicalMasksOut.primaryMasks.x;
    const float talusDeposit = physicalMasksOut.primaryMasks.y;
    const float alluvialSediment = physicalMasksOut.primaryMasks.z;
    const float waterFlowAccumulation = physicalMasksOut.primaryMasks.w;
    const float aeolianSand = physicalMasksOut.secondaryMasks.y;
    const float massWasting = physicalMasksOut.tertiaryMasks.w;
    const float bareGroundMask = 1.0 - smoothstep(0.12, 0.45, columnContextInOut.surficialThicknesses.z);
    const float steepDebrisMask = bareGroundMask * smoothstep(0.28, 0.68, columnContextInOut.elevationAndWater.w);
    const float gentleDepositMask = bareGroundMask * (1.0 - smoothstep(0.85, 1.85, columnContextInOut.elevationAndWater.w));

    columnContextInOut.gatesAndExposure.w = lerp(
        columnContextInOut.gatesAndExposure.w,
        max(columnContextInOut.gatesAndExposure.w, bedrockExposure * steepDebrisMask), blendWeight);
    columnContextInOut.macroCoupling.y = lerp(
        columnContextInOut.macroCoupling.y,
        saturate(max(columnContextInOut.macroCoupling.y, (talusDeposit * 0.72 + massWasting * 0.42) * steepDebrisMask)),
        blendWeight);
    columnContextInOut.fluidWetness = lerp(
        columnContextInOut.fluidWetness,
        saturate(max(columnContextInOut.fluidWetness, waterFlowAccumulation * 0.72 * gentleDepositMask)), blendWeight);
    columnContextInOut.surficialThicknesses.x = lerp(
        columnContextInOut.surficialThicknesses.x,
        max(columnContextInOut.surficialThicknesses.x, (alluvialSediment * 1.1 + aeolianSand * 0.95) * gentleDepositMask),
        blendWeight);
}

// Applies the full 12-channel live Meso physical mask suite to SurficialMantleResult via uniform optical table rows.
void applyLiveMesoPhysicalMasksToMantle(LiveMesoPhysicalMasksSample physicalMasks, float vegetationCoverFactor,
                                        float pixelConeRadiusMeters, inout SurficialMantleResult mantleResultInOut) {
    // Fade in Meso macro optical modulation smoothly past the Band A<->B seam so Band A and near Band B match cleanly.
    const float bandTransitionGate = smoothstep(0.22, 0.85, pixelConeRadiusMeters);
    const float blendWeight = physicalMasks.blendWeight * bandTransitionGate;
    if (blendWeight <= 1.0e-5) {
        return;
    }

    const float bedrockExposure = physicalMasks.primaryMasks.x;
    const float talusDeposit = physicalMasks.primaryMasks.y;
    const float alluvialSediment = physicalMasks.primaryMasks.z;
    const float waterFlowAccumulation = physicalMasks.primaryMasks.w;
    const float standingWaterDepthMeters = physicalMasks.secondaryMasks.x;
    const float aeolianSand = physicalMasks.secondaryMasks.y;
    const float structuralSharpness = physicalMasks.secondaryMasks.z;
    const float bedrockHardness = physicalMasks.secondaryMasks.w;
    const float effusiveDeposit = physicalMasks.tertiaryMasks.x;
    const float tephraFallout = physicalMasks.tertiaryMasks.y;
    const float dissolutionCavity = physicalMasks.tertiaryMasks.z;
    const float massWastingAndWeathering = physicalMasks.tertiaryMasks.w;

    // Snow/ice and lush vegetation naturally attenuate bare-ground mineral tints while preserving bedrock/channel cues.
    const float bareGroundGate = (1.0 - saturate(mantleResultInOut.snowIceCover) * 0.82) *
                                 (1.0 - smoothstep(0.12, 0.48, vegetationCoverFactor) * 0.85) * blendWeight;
    if (bareGroundGate <= 1.0e-4) {
        return;
    }

    // 1. Aeolian sand blanket.
    const float sandWeight = saturate(aeolianSand * 0.90) * bareGroundGate;
    if (sandWeight > 0.04) {
        const SurfaceMatterOpticalRow sandRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSandAeolian);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, sandRow.primaryLinearAlbedoRgb, sandWeight);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, sandRow.primaryRoughness, sandWeight);
        applySurficialOverlayMatterClassTransition(sandWeight, surfaceMatterClassSandAeolian,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 2. Alluvial fine sediment & valley floor deposits.
    const float alluvialWeight = saturate(alluvialSediment * 0.72) * bareGroundGate * (1.0 - sandWeight * 0.65);
    if (alluvialWeight > 0.04) {
        const SurfaceMatterOpticalRow soilRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSoilClayLoam);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, soilRow.primaryLinearAlbedoRgb, alluvialWeight * 0.80);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, soilRow.primaryRoughness, alluvialWeight * 0.75);
        applySurficialOverlayMatterClassTransition(alluvialWeight, surfaceMatterClassSoilClayLoam,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 3. Gravitational talus scree, tephra blanket, and mass-wasting debris aprons.
    const float debrisWeight =
        saturate(max(talusDeposit * 0.82, max(massWastingAndWeathering * 0.78, tephraFallout * 0.74))) * bareGroundGate;
    if (debrisWeight > 0.04) {
        const SurfaceMatterOpticalRow debrisRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassTalusScree);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, debrisRow.primaryLinearAlbedoRgb, debrisWeight * 0.78);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, debrisRow.primaryRoughness, debrisWeight * 0.75);
        applySurficialOverlayMatterClassTransition(debrisWeight, surfaceMatterClassTalusScree,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 4. Fresh solidified effusive flow sheets & soluble carbonate dissolution cavities.
    const float effusiveWeight = saturate(effusiveDeposit * 0.88) * bareGroundGate;
    if (effusiveWeight > 0.04) {
        const SurfaceMatterOpticalRow maficRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassMaficCrystalline);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, maficRow.primaryLinearAlbedoRgb, effusiveWeight * 0.88);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, maficRow.primaryRoughness, effusiveWeight * 0.82);
        applySurficialOverlayMatterClassTransition(effusiveWeight, surfaceMatterClassMaficCrystalline,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    const float dissolutionWeight = saturate(dissolutionCavity * 0.76) * bareGroundGate;
    if (dissolutionWeight > 0.04) {
        const SurfaceMatterOpticalRow carbonateRow =
            lookupSurfaceMatterOpticalRow(surfaceMatterClassCarbonateLimestone);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, carbonateRow.primaryLinearAlbedoRgb, dissolutionWeight * 0.65);
        applySurficialOverlayMatterClassTransition(dissolutionWeight, surfaceMatterClassCarbonateLimestone,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 5. Structural bedrock competence sheen & Lekner-Dorf channel/shoreline wetness darkening.
    const float competenceContrast =
        lerp(0.94, 1.06, saturate(bedrockHardness * 0.65 + structuralSharpness * 0.35)) *
        lerp(1.0, 1.04, saturate(bedrockExposure));
    mantleResultInOut.linearAlbedoRgb = saturate(mantleResultInOut.linearAlbedoRgb * lerp(1.0, competenceContrast, blendWeight));

    const float shorelineWetness = smoothstep(0.01, 0.35, standingWaterDepthMeters) * 0.85;
    const float mesoWetness = saturate(max(waterFlowAccumulation * 0.78, shorelineWetness)) * blendWeight;
    if (mesoWetness > mantleResultInOut.wetness) {
        const float additionalWetness = mesoWetness - mantleResultInOut.wetness;
        mantleResultInOut.linearAlbedoRgb =
            evaluateWetSurfaceAlbedoRgb(mantleResultInOut.linearAlbedoRgb, additionalWetness);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, 0.14, additionalWetness * 0.78);
        mantleResultInOut.wetness = mesoWetness;
    }
}

// Micro-scale (0.1..2 m) fissure/vein anchor contrast for near-Band-B exposed fractured bedrock (Phase 4 #662 hook),
// Nyquist-gated strictly to close footprints so distant Band B/C ridges stay completely alias-free.
void applyBandBMicroFissureVeinAnchorOptics(SparseSdfGridUniforms gridUniforms, float3 hitChartPointMeters,
                                            float3 hitChartNormalUnit, float bedrockHardness, float vegetationCover,
                                            float pixelConeRadiusMeters, inout float fractureProximityInOut,
                                            inout SurficialMantleResult mantleResultInOut) {
    const float nyquistGate = 1.0 - smoothstep(0.10, 0.42, pixelConeRadiusMeters);
    if (nyquistGate <= 1.0e-3) {
        return;
    }
    const float naturalRestWeight = evaluateSurfaceAnchorNaturalRestWeight(gridUniforms, hitChartPointMeters);
    const float microFissureWeight =
        evaluateMicroFissureVeinAnchorWeight(gridUniforms, hitChartPointMeters, hitChartNormalUnit, bedrockHardness,
                                             fractureProximityInOut, naturalRestWeight) *
        nyquistGate;
    const float exposedMask = microFissureWeight * (1.0 - saturate(mantleResultInOut.snowIceCover)) *
                              (1.0 - smoothstep(0.12, 0.45, vegetationCover));
    if (exposedMask > 1.0e-3) {
        fractureProximityInOut = max(fractureProximityInOut, exposedMask * 0.55);
        mantleResultInOut.linearAlbedoRgb *= lerp(float3(1.0, 1.0, 1.0), float3(0.88, 0.89, 0.91), exposedMask * 0.45);
        mantleResultInOut.roughness =
            lerp(mantleResultInOut.roughness, max(mantleResultInOut.roughness - 0.08, 0.24), exposedMask * 0.42);
    }
}
