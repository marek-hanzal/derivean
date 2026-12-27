// Per-vertex volumetric matter detail modulation over the 7-layer baked geological Texture2DArray pairs:
// preserves authoritative CPU mineralogy albedo, iron-oxide strata bands, dark clay crack walls, and snow/ice hues
// while applying top-2 height-interlocked micro-normals, micro-POM, cavity AO, height micro-shadowing, and wetness.
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/VolumetricTerrainCommon.slang"

struct VolumetricMatterShadingResult {
    float3 albedoRgb;
    float3 perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
    float cavityAmbientOcclusion;
    float directHeightMicroShadow;
    float vegetationVelvetWeight;
};

float2 resolveVolumetricDetailPhaseOffset(int layerIndex) {
    if (layerIndex == 1) return float2(0.11, 0.27);
    if (layerIndex == 2) return float2(0.43, 0.17);
    if (layerIndex == 3) return float2(0.29, 0.67);
    if (layerIndex == 4) return float2(0.23, 0.41);
    if (layerIndex == 5) return float2(0.37, 0.71);
    if (layerIndex == 6) return float2(0.61, 0.29);
    return float2(0.0, 0.0);
}

void selectTopTwoVolumetricDetailLayers(float layerWeights[7], out int primaryLayerOut, out float primaryWeightOut,
                                        out int secondaryLayerOut, out float secondaryWeightOut) {
    primaryLayerOut = 0;
    primaryWeightOut = layerWeights[0];
    secondaryLayerOut = 1;
    secondaryWeightOut = -1.0;
    [unroll]
    for (int candidateLayer = 1; candidateLayer < 7; ++candidateLayer) {
        const float candidateWeight = layerWeights[candidateLayer];
        if (candidateWeight > primaryWeightOut) {
            secondaryLayerOut = primaryLayerOut;
            secondaryWeightOut = primaryWeightOut;
            primaryLayerOut = candidateLayer;
            primaryWeightOut = candidateWeight;
        } else if (candidateWeight > secondaryWeightOut) {
            secondaryLayerOut = candidateLayer;
            secondaryWeightOut = candidateWeight;
        }
    }
    secondaryWeightOut = max(secondaryWeightOut, 0.0);
}

VolumetricMatterShadingResult evaluateVolumetricMatterShading(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray,
    VolumetricTerrainVertexOutput input, uint2 surfaceGridOriginCells, uint surfaceCellsPerMeter,
    float3 materialDerivativeX, float3 materialDerivativeY, float3 surfaceNormalUnit, float3 radialUpUnit,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float eyeDistanceMeters
) {
    const float bedrockWeight = saturate(input.primarySurfaceWeights.x);
    const float talusWeight = saturate(input.primarySurfaceWeights.y);
    const float soilClayWeight = saturate(input.primarySurfaceWeights.z);
    const float vegetationTurfWeight = saturate(input.primarySurfaceWeights.w);
    const float snowFirnWeight = saturate(input.cryosphereAndSandWeights.x);
    const float glacialBlueIceWeight = saturate(input.cryosphereAndSandWeights.y);
    const float sandAeolianWeight = saturate(input.cryosphereAndSandWeights.z);
    const float evaporiteWeight = saturate(input.cryosphereAndSandWeights.w);
    const float snowIceCover = saturate(snowFirnWeight + glacialBlueIceWeight);
    const float soilAndTurfWeight = saturate(soilClayWeight + vegetationTurfWeight);

    float layerWeights[7];
    layerWeights[0] = max(input.bedrockLithologyWeights.x, 0.0);
    layerWeights[1] = max(input.bedrockLithologyWeights.y, 0.0);
    layerWeights[2] = max(input.bedrockLithologyWeights.z, 0.0);
    layerWeights[3] = max(input.bedrockLithologyWeights.w, 0.0);
    layerWeights[4] = talusWeight;
    layerWeights[5] = soilAndTurfWeight;
    layerWeights[6] = snowIceCover + sandAeolianWeight + evaporiteWeight;

    int primaryLayer = 0;
    int secondaryLayer = 1;
    float primaryWeight = 0.0;
    float secondaryWeight = 0.0;
    selectTopTwoVolumetricDetailLayers(layerWeights, primaryLayer, primaryWeight, secondaryLayer, secondaryWeight);

    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(max(surfaceCellsPerMeter, 1u));
    const PreparedSurfaceDetailFrame detailFrame = prepareSurfaceDetailFrame(
        voxelCoordinates, surfaceGridOriginCells, surfaceCellsPerMeter, materialDerivativeX, materialDerivativeY,
        surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters);

    const float primaryLayerFloat = float(primaryLayer);
    const float2 primaryPhaseOffset = resolveVolumetricDetailPhaseOffset(primaryLayer);
    const float2 sharedParallaxCoordinate = evaluateSingleDominantMicroParallax(
        normalHeightCavityArray, detailFrame, primaryLayerFloat, primaryPhaseOffset);
    BakedSurfaceDetailSample blendedDetail = samplePreparedDetailLayer(
        normalHeightCavityArray, materialDetailArray, detailFrame, primaryLayerFloat, primaryPhaseOffset,
        sharedParallaxCoordinate);

    const float closeContactEnvelope = 1.0 - smoothstep(10.0, 28.0, eyeDistanceMeters);
    const float microBreakupFade = 1.0 - smoothstep(35.0, 260.0, eyeDistanceMeters) * 0.65;
    if (secondaryWeight > 0.08 && primaryWeight + secondaryWeight > 1.0e-4) {
        const float secondaryLayerFloat = float(secondaryLayer);
        const float2 secondaryPhaseOffset = resolveVolumetricDetailPhaseOffset(secondaryLayer);
        const BakedSurfaceDetailSample secondaryDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, secondaryLayerFloat, secondaryPhaseOffset,
            sharedParallaxCoordinate);
        const float rawSecondaryShare = saturate(secondaryWeight / (primaryWeight + secondaryWeight));
        const float boundaryBand = 4.0 * rawSecondaryShare * (1.0 - rawSecondaryShare);
        const float heightContrast = (secondaryDetail.height - blendedDetail.height) * 0.28 * microBreakupFade;
        const float sharpenedSecondaryShare = saturate(rawSecondaryShare + heightContrast * boundaryBand);
        blendPreparedDetailSampleChannels(blendedDetail, secondaryDetail, sharpenedSecondaryShare, 1.0);
        // Subtle contact crease tightening where two distinct 3D materials meet (e.g. snow lip over granite or turf rim).
        blendedDetail.cavityAmbientOcclusion *= (1.0 - 0.16 * boundaryBand * closeContactEnvelope);
    }

    const float directHeightMicroShadow = evaluateSingleDominantHeightMicroShadow(
        normalHeightCavityArray, detailFrame, primaryLayerFloat, primaryPhaseOffset, sharedParallaxCoordinate,
        blendedDetail.height);

    // Strictly preserve authoritative per-vertex mineralogy albedo & iron-oxide strata bands with bounded micro-contrast
    // aligned to SurfacePhysicalLayerStack so the 1,536 m volumetric-to-heightfield handoff has zero brightness step.
    const float3 authoritativeAlbedo = clamp(input.linearAlbedoAndBakedOcclusion.xyz, float3(0.015), float3(0.96));
    const float mineralMicroContrast = lerp(0.70, 0.45, vegetationTurfWeight);
    const float cryosphereIceShare = snowIceCover > 1.0e-4 ? saturate(glacialBlueIceWeight / snowIceCover) : 0.0;
    const float cryosphereMicroContrast = lerp(0.24, 0.32, cryosphereIceShare);
    const float microAlbedoAmplitude = lerp(mineralMicroContrast, cryosphereMicroContrast, snowIceCover);
    const float weatheringDistanceFade = 1.0 - smoothstep(350.0, 1400.0, eyeDistanceMeters);
    const float broadWeatheringModulation =
        1.0 + (0.06 * detailFrame.macroPatchVariation + 0.04 * detailFrame.mediumPatchVariation) *
                  (1.0 - snowIceCover) * weatheringDistanceFade;
    const float snowEdgeHighlight = 0.08 * blendedDetail.edgeWear * snowFirnWeight;
    float3 shadedAlbedo = authoritativeAlbedo * broadWeatheringModulation *
                          (1.0 + microAlbedoAmplitude * (blendedDetail.albedoModulation - 0.5) + snowEdgeHighlight);
    if (vegetationTurfWeight > 0.05) {
        // Match heightfield foliage tuft shading: warm sunlit grass tips vs deeper shaded roots & organic patch hues.
        const float tuftLift = smoothstep(0.42, 0.92, blendedDetail.height);
        const float3 turfModulated =
            lerp(shadedAlbedo * float3(0.76, 0.74, 0.65), shadedAlbedo * float3(1.16, 1.12, 0.88), tuftLift) *
            (1.0 + 0.12 * blendedDetail.edgeWear);
        shadedAlbedo = lerp(shadedAlbedo, turfModulated, vegetationTurfWeight);
    }
    const float mineralRockWeight = saturate(bedrockWeight + talusWeight);
    if (mineralRockWeight > 0.05) {
        const float fractureEdgeWear = blendedDetail.edgeWear * mineralRockWeight * (1.0 - snowIceCover);
        const float edgeWearStrength = lerp(0.22, 0.36, saturate(talusWeight / mineralRockWeight));
        shadedAlbedo = lerp(shadedAlbedo, max(shadedAlbedo * 1.28, float3(0.17, 0.165, 0.16)),
                            fractureEdgeWear * edgeWearStrength);
    }

    const float stratigraphicBandPhase = saturate(input.opticalStrataAndTemperature.z);
    const float strataRoughnessOffset = (stratigraphicBandPhase - 0.5) * 0.10 * bedrockWeight;
    const float mineralRoughnessAmplitude = lerp(lerp(0.40, 0.30, soilClayWeight), 0.16, vegetationTurfWeight);
    const float cryosphereRoughnessAmplitude = lerp(0.26, 0.14, cryosphereIceShare);
    const float detailRoughnessAmplitude = lerp(mineralRoughnessAmplitude, cryosphereRoughnessAmplitude, snowIceCover);
    float resolvedRoughness = clamp(
        input.opticalStrataAndTemperature.x + detailRoughnessAmplitude * (blendedDetail.roughnessOffset - 0.5) +
            strataRoughnessOffset - 0.08 * blendedDetail.edgeWear * bedrockWeight,
        0.14, 0.97);

    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float wetness = saturate(input.opticalStrataAndTemperature.y);
    const float dryGroundWetness = wetness * (1.0 - snowIceCover);
    float effectiveFilmWetness = 0.0;
    const float mineralNormalScale = lerp(1.15, 1.0, soilClayWeight);
    const float detailNormalScale = lerp(lerp(mineralNormalScale, 0.72, vegetationTurfWeight), 0.85, snowIceCover);
    float3 normalTiltChart = blendedDetail.normalTiltChart * detailNormalScale;
    if (dryGroundWetness > 0.12) {
        shadedAlbedo *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * vegetationTurfWeight));
        const float dampBlend = smoothstep(0.12, 0.70, dryGroundWetness);
        const float dampMineralRoughness = lerp(resolvedRoughness, clamp(0.46 + 0.10 * blendedDetail.height, 0.46, 0.56), dampBlend);
        const float dampTurfRoughness = lerp(resolvedRoughness, max(resolvedRoughness * 0.85, 0.74), dampBlend);
        const float dampRoughness = lerp(dampMineralRoughness, dampTurfRoughness, vegetationTurfWeight);
        const float puddleMask = smoothstep(-0.025, 0.025, dryGroundWetness * 0.68 - blendedDetail.height) *
            smoothstep(0.36, 0.56, dryGroundWetness) * (1.0 - smoothstep(0.16, 0.40, slopeGradient)) *
            (1.0 - 0.95 * vegetationTurfWeight);
        resolvedRoughness = lerp(dampRoughness, 0.10, puddleMask);
        normalTiltChart *= (1.0 - 0.92 * puddleMask);
        effectiveFilmWetness = lerp(smoothstep(0.12, 0.30, dryGroundWetness) * dryGroundWetness * 0.35, 1.0, puddleMask) *
            (1.0 - 0.85 * vegetationTurfWeight);
    }

    const float3 worldTilt = normalTiltChart.x * detailFrame.eastTangentUnit +
                             normalTiltChart.y * detailFrame.radialUpUnit +
                             normalTiltChart.z * detailFrame.southTangentUnit;
    const float3 tangentTilt = worldTilt - surfaceNormalUnit * dot(worldTilt, surfaceNormalUnit);
    const float tangentTiltLength = length(tangentTilt);
    const float3 boundedTilt = tangentTiltLength > 1.0e-5
        ? (tangentTilt * (1.45 * rsqrt(1.45 * 1.45 + tangentTiltLength * tangentTiltLength)))
        : float3(0.0, 0.0, 0.0);
    float3 perturbedNormalUnit = normalize(surfaceNormalUnit + boundedTilt);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.02 - normalDotView));
    }

    const float snowSparkle = snowFirnWeight * blendedDetail.edgeWear * 0.55 * closeContactEnvelope;
    VolumetricMatterShadingResult result;
    result.albedoRgb = min(shadedAlbedo, float3(0.98, 0.98, 0.98));
    result.perturbedNormalUnit = perturbedNormalUnit;
    result.resolvedOpticalChannels = float4(resolvedRoughness, effectiveFilmWetness, bedrockWeight, snowIceCover);
    result.unresolvedNormalVariance = 0.35 * blendedDetail.toksvigVariance;
    result.snowCrystalSparkle = snowSparkle;
    result.cavityAmbientOcclusion = clamp(blendedDetail.cavityAmbientOcclusion, 0.15, 1.0);
    result.directHeightMicroShadow = directHeightMicroShadow;
    result.vegetationVelvetWeight = vegetationTurfWeight;
    return result;
}
