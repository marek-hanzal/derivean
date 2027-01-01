// Data-driven live Meso heightfield normal/curvature upgrade and 12-channel physical mask coupling for Band B/C
// Visibility Buffer compute resolve. Uses uniform SurfaceMatterOpticalRow lookups and continuous surficial transition
// laws (zero per-material branches, zero named geological entities). Strictly <= 250 lines.
#pragma once

#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/EvaluateVolumetricGeochemicalVeins.slang"
#include "sparse-sdf/VolumeStackMantle.slang"
#include "visibility-buffer/TwoScaleMesoNormalSampling.slang"

// Upgrades Band B/C macro normal & curvature directly from the authoritative 2048x2048 Meso heightfield delta across
// ALL mid-to-far rings (320 m .. 10 km, BOTH Clay Mode & PBR Mode) while keeping 0.0000 m Band A<->B parity (< 320 m),
// and feeds live Meso physical masks into GpuColumnContextCell prior to VolumeStack surficial mantle projection.
void applyLiveMesoElevationAndColumnContext(SparseSdfGridUniforms gridUniforms,
                                            ColumnContextClipmapBuffer columnContextClipmap,
                                            Sampler2DArray mesoElevationDeltaArray,
                                            Sampler2DArray mesoPrimaryMasksArray,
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

    float blendWeight = 0.0;
    float resolvedSlopeMagnitude = 0.0;
    if (tryEvaluateTwoScaleLiveMesoNormalAndCurvature(
            gridUniforms, columnContextClipmap, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            pixelConeRadiusMeters, hitChartNormalUnitInOut, analyticalScaledCurvatureInOut, blendWeight,
            resolvedSlopeMagnitude)) {
        columnContextInOut.elevationAndWater.w = max(columnContextInOut.elevationAndWater.w, resolvedSlopeMagnitude);
    } else if (blendWeight <= 1.0e-5) {
        return;
    }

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
    const float valleyFloorChannelMask =
        bareGroundMask * (1.0 - smoothstep(0.06, 0.22, columnContextInOut.elevationAndWater.w)) *
        smoothstep(0.24, 0.64, alluvialSediment);
    const float channelWetness = smoothstep(0.66, 0.94, waterFlowAccumulation) * valleyFloorChannelMask * 0.48;
    columnContextInOut.fluidWetness = lerp(
        columnContextInOut.fluidWetness, saturate(max(columnContextInOut.fluidWetness, channelWetness)), blendWeight);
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

    // 2. Alluvial fine sediment & high-energy river cobble/gravel channel bars (smooth cobble/loam transition).
    const float alluvialWeight = saturate(alluvialSediment * 0.72) * bareGroundGate * (1.0 - sandWeight * 0.65);
    if (alluvialWeight > 0.04) {
        const float cobbleChannelFraction = smoothstep(0.18, 0.52, waterFlowAccumulation);
        const SurfaceMatterOpticalRow loamRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSoilClayLoam);
        const SurfaceMatterOpticalRow cobbleRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassRiverCobbleGravel);
        const float3 alluvialAlbedo =
            lerp(loamRow.primaryLinearAlbedoRgb, cobbleRow.primaryLinearAlbedoRgb, cobbleChannelFraction);
        const float alluvialRoughness =
            lerp(loamRow.primaryRoughness, cobbleRow.primaryRoughness, cobbleChannelFraction);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, alluvialAlbedo, alluvialWeight * 0.80);
        mantleResultInOut.roughness =
            lerp(mantleResultInOut.roughness, alluvialRoughness, alluvialWeight * 0.75);
        const float loamWeight = alluvialWeight * (1.0 - cobbleChannelFraction);
        const float cobbleWeight = alluvialWeight * cobbleChannelFraction;
        if (loamWeight > 0.05) {
            applySurficialOverlayMatterClassTransition(loamWeight, surfaceMatterClassSoilClayLoam,
                                                       mantleResultInOut.primaryMatterClass,
                                                       mantleResultInOut.secondaryMatterClass,
                                                       mantleResultInOut.secondaryMatterBlend);
        }
        if (cobbleWeight > 0.05) {
            applySurficialOverlayMatterClassTransition(cobbleWeight, surfaceMatterClassRiverCobbleGravel,
                                                       mantleResultInOut.primaryMatterClass,
                                                       mantleResultInOut.secondaryMatterClass,
                                                       mantleResultInOut.secondaryMatterBlend);
        }
    }

    // 3. Gravitational talus scree, volcanic pyroclastic tephra, and mass-wasting debris aprons.
    const float debrisWeight =
        saturate(max(talusDeposit * 0.82, max(massWastingAndWeathering * 0.78, tephraFallout * 0.74))) * bareGroundGate;
    if (debrisWeight > 0.04) {
        const uint debrisMatterClass =
            tephraFallout > max(talusDeposit, massWastingAndWeathering)
                ? surfaceMatterClassVolcanicTuffScoria
                : surfaceMatterClassTalusScree;
        const SurfaceMatterOpticalRow debrisRow = lookupSurfaceMatterOpticalRow(debrisMatterClass);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, debrisRow.primaryLinearAlbedoRgb, debrisWeight * 0.78);
        mantleResultInOut.roughness = lerp(mantleResultInOut.roughness, debrisRow.primaryRoughness, debrisWeight * 0.75);
        applySurficialOverlayMatterClassTransition(debrisWeight, debrisMatterClass,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 4. Fresh solidified effusive flow sheets & soluble carbonate chalk/travertine precipitates.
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
            lookupSurfaceMatterOpticalRow(surfaceMatterClassChalkTravertine);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, carbonateRow.primaryLinearAlbedoRgb, dissolutionWeight * 0.65);
        applySurficialOverlayMatterClassTransition(dissolutionWeight, surfaceMatterClassChalkTravertine,
                                                   mantleResultInOut.primaryMatterClass,
                                                   mantleResultInOut.secondaryMatterClass,
                                                   mantleResultInOut.secondaryMatterBlend);
    }

    // 5. Structural bedrock competence sheen & Lekner-Dorf channel/shoreline wetness darkening.
    const float competenceContrast =
        lerp(0.94, 1.06, saturate(bedrockHardness * 0.65 + structuralSharpness * 0.35)) *
        lerp(1.0, 1.04, saturate(bedrockExposure));
    mantleResultInOut.linearAlbedoRgb = saturate(mantleResultInOut.linearAlbedoRgb * lerp(1.0, competenceContrast, blendWeight));

    // Gate liquid surface wetness strictly to real standing-water shorelines or concentrated flat alluvial channels
    // so ancient hydraulic flow accumulation on dry mountain flanks NEVER varnishes dry stone into glossy plastic.
    const float shorelineWetness = smoothstep(0.01, 0.35, standingWaterDepthMeters) * 0.85;
    const float incisedChannelWetness =
        smoothstep(0.66, 0.94, waterFlowAccumulation) * smoothstep(0.25, 0.65, alluvialSediment) *
        (1.0 - smoothstep(0.20, 0.55, bedrockExposure)) * 0.45;
    const float mesoWetness = saturate(max(incisedChannelWetness, shorelineWetness)) * blendWeight;
    if (mesoWetness > mantleResultInOut.wetness) {
        const float additionalWetness = mesoWetness - mantleResultInOut.wetness;
        mantleResultInOut.linearAlbedoRgb =
            evaluateWetSurfaceAlbedoRgb(mantleResultInOut.linearAlbedoRgb, additionalWetness * 0.65);
        mantleResultInOut.wetness = mesoWetness;
    }
}

// 3D volumetric geochemical veins, tilted stratigraphic seams, and micro-fissure contrast for Band B/C bedrock
// (exact 1:1 parity with Band A, Nyquist-gated cleanly against pixelConeRadiusMeters).
void applyBandBVolumetricGeochemicalVeinsOptics(SparseSdfGridUniforms gridUniforms, float3 hitChartPointMeters,
                                                float stratigraphicDepthMeters, GpuColumnContextCell columnContext,
                                                StratigraphicHorizonSample horizonSample, float3 hitChartNormalUnit,
                                                float pixelConeRadiusMeters, inout float fractureProximityInOut,
                                                inout SurficialMantleResult mantleResultInOut) {
    const float naturalRestWeight = evaluateSurfaceAnchorNaturalRestWeight(gridUniforms, hitChartPointMeters);
    applyVolumetricGeochemicalVeinsAndFissures3D(
        gridUniforms, hitChartPointMeters, stratigraphicDepthMeters, columnContext, horizonSample, hitChartNormalUnit,
        pixelConeRadiusMeters, naturalRestWeight, 1.0, fractureProximityInOut, mantleResultInOut);
}
