// Register-compact native-fp16 streaming triplanar PBR sampler for steep dry terrain tiles (<= 190 lines, zero clones).
#pragma once

#include "visibility-buffer/DeferredTerrainStreamingStochasticPbr.slang"

struct StreamingTriplanarContext {
    float cacheLayerIndex;
    half3 prunedWeights;
    float3 scaledGroundPosition;
    float3 scaledCliffPosition;
    float2 cliffFootprintPair;
    float2 groundFootprintPair;
    half3 referenceMeanLinearAlbedo;
    half beddingOrientationStrength;
    half horizontalReliefRetention;
    half stochasticBlendContrast;
};

struct StreamingTriplanarAccumulators {
    half3 linearAlbedo;
    half height;
    half roughness;
    half occlusion;
    half3 chartGradient;
    half weight;
};

void accumulateStreamingCliffPlanePbrTap(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray,
    StreamingTriplanarContext context, float2 baseCliffCoordinates, float2 cliffGradientX, float2 cliffGradientY,
    float cliffVerticalStochasticScale, float scaleMultiplier, float cliffCosine, float cliffSine,
    float2 planeTextureOffset, half slopeGain, half planeWeight, bool useStochasticTiling, uint planeSaltOffset,
    bool mapSlopeToAxisZ, inout StreamingTriplanarAccumulators accumulatorsInOut
) {
    const half cliffCosineHalf = half(cliffCosine);
    const half cliffSineHalf = half(cliffSine);
    const float2 textureCoordinates =
        float2(cliffCosine * baseCliffCoordinates.x - cliffSine * baseCliffCoordinates.y,
               cliffSine * baseCliffCoordinates.x + cliffCosine * baseCliffCoordinates.y) *
            scaleMultiplier +
        planeTextureOffset;
    const StochasticProceduralPbrTapSample cliffTap = useStochasticTiling
        ? sampleStreamingStochasticPbrLayer(
              albedoHeightArray, normalRoughnessOcclusionArray, context.cacheLayerIndex, textureCoordinates,
              cliffGradientX, cliffGradientY, context.referenceMeanLinearAlbedo, cliffVerticalStochasticScale,
              context.stochasticBlendContrast, planeSaltOffset)
        : sampleDirectProceduralPbrLayer(
              albedoHeightArray, normalRoughnessOcclusionArray, context.cacheLayerIndex, textureCoordinates,
              cliffGradientX, cliffGradientY);
    const half2 slopeTexture =
        half2(cliffCosineHalf * cliffTap.tangentSlope.x + cliffSineHalf * cliffTap.tangentSlope.y,
              -cliffSineHalf * cliffTap.tangentSlope.x + cliffCosineHalf * cliffTap.tangentSlope.y) *
        slopeGain;
    accumulatorsInOut.linearAlbedo += cliffTap.linearAlbedo * planeWeight;
    accumulatorsInOut.height += cliffTap.microHeight * planeWeight;
    accumulatorsInOut.roughness += cliffTap.perceptualRoughness * planeWeight;
    accumulatorsInOut.occlusion += cliffTap.cavityAmbientOcclusion * planeWeight;
    accumulatorsInOut.chartGradient +=
        (mapSlopeToAxisZ ? half3(slopeTexture.x, slopeTexture.y, half(0.0h))
                         : half3(half(0.0h), slopeTexture.y, slopeTexture.x)) *
        planeWeight;
    accumulatorsInOut.weight += planeWeight;
}

void accumulateStreamingTriplanarPbrTier(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray,
    StreamingTriplanarContext context, float scaleMultiplier, float2 cliffRotationCosineSine,
    float2 groundRotationCosineSine, float2 planeTextureOffset, half slopeGain, half tierWeight,
    bool useStochasticTiling, uint tierSaltOffset, inout StreamingTriplanarAccumulators accumulatorsInOut
) {
    const float cliffCosine = cliffRotationCosineSine.x;
    const float cliffSine = cliffRotationCosineSine.y;
    const float2 cliffGradientX = float2(cliffCosine, cliffSine) * (context.cliffFootprintPair.x * scaleMultiplier);
    const float2 cliffGradientY = float2(-cliffSine, cliffCosine) * (context.cliffFootprintPair.y * scaleMultiplier);
    const float cliffVerticalStochasticScale = 1.0 - float(saturate(context.beddingOrientationStrength));

    if (context.prunedWeights.x > half(0.0h)) {
        accumulateStreamingCliffPlanePbrTap(
            albedoHeightArray, normalRoughnessOcclusionArray, context, context.scaledCliffPosition.zy, cliffGradientX,
            cliffGradientY, cliffVerticalStochasticScale, scaleMultiplier, cliffCosine, cliffSine, planeTextureOffset,
            slopeGain, context.prunedWeights.x * tierWeight, useStochasticTiling, tierSaltOffset + 131u, false,
            accumulatorsInOut);
    }
    if (context.prunedWeights.y > half(0.0h)) {
        accumulateHorizontalPlanePbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, context.cacheLayerIndex, context.scaledGroundPosition.xz,
            context.groundFootprintPair, context.referenceMeanLinearAlbedo, context.beddingOrientationStrength,
            context.horizontalReliefRetention, context.stochasticBlendContrast, scaleMultiplier,
            groundRotationCosineSine, planeTextureOffset, slopeGain, context.prunedWeights.y * tierWeight,
            useStochasticTiling, tierSaltOffset, accumulatorsInOut.linearAlbedo, accumulatorsInOut.height,
            accumulatorsInOut.roughness, accumulatorsInOut.occlusion, accumulatorsInOut.chartGradient,
            accumulatorsInOut.weight);
    }
    if (context.prunedWeights.z > half(0.0h)) {
        accumulateStreamingCliffPlanePbrTap(
            albedoHeightArray, normalRoughnessOcclusionArray, context, context.scaledCliffPosition.xy, cliffGradientX,
            cliffGradientY, cliffVerticalStochasticScale, scaleMultiplier, cliffCosine, cliffSine, planeTextureOffset,
            slopeGain, context.prunedWeights.z * tierWeight, useStochasticTiling, tierSaltOffset + 577u, true,
            accumulatorsInOut);
    }
}

TriplanarProceduralPbrSample sampleStreamingCachedProceduralPbrTriplanar(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float4 samplingControls, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, float stratigraphicDipExposure, float3 surfaceNormalChartUnit,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters,
    float grazingAnisotropyScale, bool allowStochasticTiling
) {
    const float3 clampedNormal = max(abs(surfaceNormalChartUnit), float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 normalSquared = clampedNormal * clampedNormal;
    const float3 fifthPowerWeights = normalSquared * normalSquared * clampedNormal;
    const float3 normalizedWeights =
        fifthPowerWeights / max(fifthPowerWeights.x + fifthPowerWeights.y + fifthPowerWeights.z, 1.0e-5);

    const float isotropicFootprint = max(isotropicFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float horizontalFootprint = max(horizontalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float verticalFootprint = max(verticalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float grazingScale = clamp(grazingAnisotropyScale, 1.0, 4.0);
    const float minorLift = lerp(1.0, 1.18, smoothstep(1.20, 3.0, grazingScale)) * 1.06;
    const float footprintCap = isotropicFootprint * 6.0;
    const float majorGrazing = isotropicFootprint * grazingScale * 1.06;
    const float alignedVerticalMeters =
        lerp(materialCoordinatesMeters.y, stratigraphicHeightMeters, saturate(stratigraphicDipExposure) * 0.85);

    StreamingTriplanarContext context;
    context.cacheLayerIndex = cacheLayerIndex;
    context.prunedWeights = half3(max(normalizedWeights - float3(0.12, 0.12, 0.12), float3(0.0, 0.0, 0.0)));
    context.scaledGroundPosition = materialCoordinatesMeters * inverseTileSpanPerMeter;
    context.scaledCliffPosition =
        float3(materialCoordinatesMeters.x, alignedVerticalMeters, materialCoordinatesMeters.z) *
        inverseTileSpanPerMeter;
    context.cliffFootprintPair = float2(
        min(majorGrazing, footprintCap),
        min(max(verticalFootprint * 1.06, isotropicFootprint * minorLift), footprintCap));
    context.groundFootprintPair = float2(
        isotropicFootprint * minorLift,
        min(max(horizontalFootprint * 1.06, majorGrazing), footprintCap));
    context.referenceMeanLinearAlbedo = half3(clamp(mineralogyReferenceTint, float3(0.005), float3(1.0)));
    context.beddingOrientationStrength = half(saturate(samplingControls.x));
    context.horizontalReliefRetention = half(clamp(samplingControls.z, 0.62, 0.96));
    context.stochasticBlendContrast = half(clamp(samplingControls.w, 0.65, 1.0));

    const float fineDetailFrequencyScale = clamp(samplingControls.y, 1.0, 2.2);
    const ProceduralPbrTierWeights tierWeights = evaluateProceduralPbrTierWeights(isotropicFootprint);
    const float2 broadCliffRotation =
        (context.beddingOrientationStrength > half(0.25h)) ? float2(1.0, 0.0) : float2(-0.60, 0.80);

    StreamingTriplanarAccumulators accumulators;
    accumulators.linearAlbedo = half3(0.0h, 0.0h, 0.0h);
    accumulators.height = half(0.0h);
    accumulators.roughness = half(0.0h);
    accumulators.occlusion = half(0.0h);
    accumulators.chartGradient = half3(0.0h, 0.0h, 0.0h);
    accumulators.weight = half(0.0h);

    if (tierWeights.fineTierWeight > half(0.02h)) {
        accumulateStreamingTriplanarPbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, context, fineDetailFrequencyScale, float2(1.0, 0.0),
            float2(1.0, 0.0), float2(0.0, 0.0), half(1.0h), tierWeights.fineTierWeight, allowStochasticTiling, 101u,
            accumulators);
    } else if (tierWeights.broadTierWeight > half(0.02h)) {
        accumulateStreamingTriplanarPbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, context, 0.036, broadCliffRotation, float2(-0.60, 0.80),
            float2(0.63, 0.19), half(0.78h), tierWeights.broadTierWeight, false, 823u, accumulators);
    }
    if (tierWeights.macroTierWeight > half(0.02h)) {
        accumulateStreamingTriplanarPbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, context, 0.195, float2(1.0, 0.0), float2(0.80, 0.60),
            float2(0.37, 0.71), lerp(half(0.18h), half(4.35h), tierWeights.midRangeRise), tierWeights.macroTierWeight,
            allowStochasticTiling && (tierWeights.macroTierWeight >= half(0.28h)), 409u, accumulators);
    }

    return finalizeStreamingProceduralPbrSample(
        accumulators.linearAlbedo, accumulators.height, accumulators.roughness, accumulators.occlusion,
        accumulators.chartGradient, accumulators.weight, context.referenceMeanLinearAlbedo,
        half(albedoContrastAmplitude), half(reliefAmplitude));
}
