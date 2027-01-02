// Dual-scale Deliot & Heitz (2019) variance-preserving stochastic triplanar PBR sampling library (<= 250 lines):
// pairs crisp close-up grain (Mip 0 Toksvig) with non-harmonic macro/broad rock structure across Band A/B/C with zero
// visible tiling, zero screen-space ddx/ddy seams, strata-aligned cliff orientation, and Band A <-> B continuity.
// References: Deliot & Heitz (2019); Heitz & Neyret (2018); Toksvig (2005); Mikkelsen (2020) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrHeightBlendAndWetness.slang"
#include "procedural-pbr-cache/ProceduralPbrStochasticTiling.slang"

struct TriplanarProceduralPbrSample {
    float3 relativeMineralAlbedoScale;
    float3 chartSpaceHeightGradient;
    float microHeight;
    float bakedRoughness;
    float cavityAmbientOcclusion;
};

void accumulateSingleScaleTriplanarPbrLayer(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    half3 prunedWeights, float3 scaledGroundPosition, float3 scaledCliffPosition, float2 cliffFootprintPair,
    float2 groundFootprintPair, half3 referenceMeanLinearAlbedo, half beddingOrientationStrength,
    half horizontalReliefRetention, half stochasticBlendContrast, float scaleMultiplier, float2 cliffRotationCosineSine,
    float2 groundRotationCosineSine, float2 planeTextureOffset, half slopeGain, half tierWeight,
    bool useStochasticTiling, uint tierSaltOffset, inout half3 accumulatedLinearAlbedoInOut,
    inout half accumulatedHeightInOut, inout half accumulatedRoughnessInOut, inout half accumulatedOcclusionInOut,
    inout half3 accumulatedChartGradientInOut, inout half accumulatedWeightInOut
) {
    const float cliffCosine = cliffRotationCosineSine.x;
    const float cliffSine = cliffRotationCosineSine.y;
    const float groundCosine = groundRotationCosineSine.x;
    const float groundSine = groundRotationCosineSine.y;
    const half cliffCosineHalf = half(cliffCosine);
    const half cliffSineHalf = half(cliffSine);
    const half groundCosineHalf = half(groundCosine);
    const half groundSineHalf = half(groundSine);
    const float2 cliffGradientX = float2(cliffCosine, cliffSine) * (cliffFootprintPair.x * scaleMultiplier);
    const float2 cliffGradientY = float2(-cliffSine, cliffCosine) * (cliffFootprintPair.y * scaleMultiplier);
    const float2 groundGradientX = float2(groundCosine, groundSine) * (groundFootprintPair.x * scaleMultiplier);
    const float2 groundGradientY = float2(-groundSine, groundCosine) * (groundFootprintPair.y * scaleMultiplier);
    const float cliffVerticalStochasticScale = 1.0 - float(saturate(beddingOrientationStrength));

    // X-facing cliff walls (YZ plane: u = z, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.x > half(0.0h)) {
        const float2 baseCoordinateX = scaledCliffPosition.zy;
        const float2 textureCoordinatesX =
            float2(cliffCosine * baseCoordinateX.x - cliffSine * baseCoordinateX.y,
                   cliffSine * baseCoordinateX.x + cliffCosine * baseCoordinateX.y) *
                scaleMultiplier +
            planeTextureOffset;
        const StochasticProceduralPbrTapSample tapX = useStochasticTiling
            ? sampleStochasticProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesX,
                  cliffGradientX, cliffGradientY, referenceMeanLinearAlbedo, cliffVerticalStochasticScale,
                  stochasticBlendContrast, tierSaltOffset + 131u)
            : sampleDirectProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesX,
                  cliffGradientX, cliffGradientY);
        const half2 slopeTextureX =
            half2(cliffCosineHalf * tapX.tangentSlope.x + cliffSineHalf * tapX.tangentSlope.y,
                  -cliffSineHalf * tapX.tangentSlope.x + cliffCosineHalf * tapX.tangentSlope.y) *
            slopeGain;
        const half weightX = prunedWeights.x * tierWeight;
        accumulatedLinearAlbedoInOut += tapX.linearAlbedo * weightX;
        accumulatedHeightInOut += tapX.microHeight * weightX;
        accumulatedRoughnessInOut += tapX.perceptualRoughness * weightX;
        accumulatedOcclusionInOut += tapX.cavityAmbientOcclusion * weightX;
        accumulatedChartGradientInOut += half3(half(0.0h), slopeTextureX.y, slopeTextureX.x) * weightX;
        accumulatedWeightInOut += weightX;
    }

    // Y-facing horizontal surfaces (XZ plane: full 2D Deliot-Heitz stochastic tiling without sine wobble).
    if (prunedWeights.y > half(0.0h)) {
        const float2 baseCoordinateY = scaledGroundPosition.xz;
        const float2 textureCoordinatesY =
            float2(groundCosine * baseCoordinateY.x - groundSine * baseCoordinateY.y,
                   groundSine * baseCoordinateY.x + groundCosine * baseCoordinateY.y) *
                scaleMultiplier +
            planeTextureOffset;
        const StochasticProceduralPbrTapSample tapY = useStochasticTiling
            ? sampleStochasticProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesY,
                  groundGradientX, groundGradientY, referenceMeanLinearAlbedo, 1.0, stochasticBlendContrast,
                  tierSaltOffset + 313u)
            : sampleDirectProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesY,
                  groundGradientX, groundGradientY);
        const half2 slopeTextureY =
            half2(groundCosineHalf * tapY.tangentSlope.x + groundSineHalf * tapY.tangentSlope.y,
                  -groundSineHalf * tapY.tangentSlope.x + groundCosineHalf * tapY.tangentSlope.y) *
            (min(slopeGain, half(1.05h)) * horizontalReliefRetention);
        const half weightY = prunedWeights.y * tierWeight;
        const half clampedBedding = saturate(beddingOrientationStrength);
        const half3 groundLinearAlbedo =
            lerp(tapY.linearAlbedo, referenceMeanLinearAlbedo, half(0.56h) * clampedBedding);
        accumulatedLinearAlbedoInOut += groundLinearAlbedo * weightY;
        accumulatedHeightInOut += tapY.microHeight * weightY;
        accumulatedRoughnessInOut += tapY.perceptualRoughness * weightY;
        accumulatedOcclusionInOut +=
            lerp(half(1.0h), tapY.cavityAmbientOcclusion, lerp(half(0.76h), half(0.38h), clampedBedding)) * weightY;
        accumulatedChartGradientInOut += half3(slopeTextureY.x, half(0.0h), slopeTextureY.y) * weightY;
        accumulatedWeightInOut += weightY;
    }

    // Z-facing cliff walls (XY plane: u = x, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.z > half(0.0h)) {
        const float2 baseCoordinateZ = scaledCliffPosition.xy;
        const float2 textureCoordinatesZ =
            float2(cliffCosine * baseCoordinateZ.x - cliffSine * baseCoordinateZ.y,
                   cliffSine * baseCoordinateZ.x + cliffCosine * baseCoordinateZ.y) *
                scaleMultiplier +
            planeTextureOffset;
        const StochasticProceduralPbrTapSample tapZ = useStochasticTiling
            ? sampleStochasticProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesZ,
                  cliffGradientX, cliffGradientY, referenceMeanLinearAlbedo, cliffVerticalStochasticScale,
                  stochasticBlendContrast, tierSaltOffset + 577u)
            : sampleDirectProceduralPbrLayer(
                  albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinatesZ,
                  cliffGradientX, cliffGradientY);
        const half2 slopeTextureZ =
            half2(cliffCosineHalf * tapZ.tangentSlope.x + cliffSineHalf * tapZ.tangentSlope.y,
                  -cliffSineHalf * tapZ.tangentSlope.x + cliffCosineHalf * tapZ.tangentSlope.y) *
            slopeGain;
        const half weightZ = prunedWeights.z * tierWeight;
        accumulatedLinearAlbedoInOut += tapZ.linearAlbedo * weightZ;
        accumulatedHeightInOut += tapZ.microHeight * weightZ;
        accumulatedRoughnessInOut += tapZ.perceptualRoughness * weightZ;
        accumulatedOcclusionInOut += tapZ.cavityAmbientOcclusion * weightZ;
        accumulatedChartGradientInOut += half3(slopeTextureZ.x, slopeTextureZ.y, half(0.0h)) * weightZ;
        accumulatedWeightInOut += weightZ;
    }
}

// Samples one cached 512x512 Toksvig-mipmapped PBR layer via dual-scale Deliot & Heitz (2019) stochastic triplanar
// sampling using native half4 texture fetches and fp16 color/roughness/AO accumulation.
TriplanarProceduralPbrSample sampleCachedProceduralPbrTriplanar(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float4 samplingControls, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, float stratigraphicDipExposure, float3 surfaceNormalChartUnit,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters,
    float grazingAnisotropyScale = 1.0, bool allowStochasticTiling = true
) {
    const float3 absoluteNormal = abs(surfaceNormalChartUnit);
    const float3 sharpWeights = pow(max(absoluteNormal, float3(1.0e-4)), float3(5.0, 5.0, 5.0));
    const float weightSum = max(sharpWeights.x + sharpWeights.y + sharpWeights.z, 1.0e-5);
    const half3 blendWeights = half3(sharpWeights / weightSum);
    const half3 prunedWeights = max(blendWeights - half3(0.12h, 0.12h, 0.12h), half3(0.0h, 0.0h, 0.0h));

    const half beddingOrientationStrength = half(saturate(samplingControls.x));
    const float fineDetailFrequencyScale = clamp(samplingControls.y, 1.0, 2.2);
    const half horizontalReliefRetention = half(clamp(samplingControls.z, 0.62, 0.96));
    const half stochasticBlendContrast = half(clamp(samplingControls.w, 0.65, 1.0));
    const half3 referenceTintHalf = half3(clamp(mineralogyReferenceTint, float3(0.0, 0.0, 0.0), float3(1.0, 1.0, 1.0)));

    const float horizontalTextureFootprint = max(horizontalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float verticalTextureFootprint = max(verticalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float isotropicTextureFootprint = max(isotropicFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float boundedGrazingScale = clamp(grazingAnisotropyScale, 1.0, 4.0);
    const float pixelDiameterFilterScale = 1.06;
    const float grazingMinorLift = lerp(1.0, 1.18, smoothstep(1.20, 3.0, boundedGrazingScale)) * pixelDiameterFilterScale;
    const float2 cliffFootprintPair = float2(
        min(isotropicTextureFootprint * boundedGrazingScale * pixelDiameterFilterScale, isotropicTextureFootprint * 6.0),
        min(max(verticalTextureFootprint * pixelDiameterFilterScale, isotropicTextureFootprint * grazingMinorLift),
            isotropicTextureFootprint * 6.0));
    const float2 groundFootprintPair = float2(
        isotropicTextureFootprint * grazingMinorLift,
        min(max(horizontalTextureFootprint * pixelDiameterFilterScale,
                isotropicTextureFootprint * boundedGrazingScale * pixelDiameterFilterScale),
            isotropicTextureFootprint * 6.0));

    const float strataAlignedVerticalMeters =
        lerp(materialCoordinatesMeters.y, stratigraphicHeightMeters, saturate(stratigraphicDipExposure) * 0.85);
    const float3 scaledGroundPosition = materialCoordinatesMeters * inverseTileSpanPerMeter;
    const float3 scaledCliffPosition =
        float3(materialCoordinatesMeters.x, strataAlignedVerticalMeters, materialCoordinatesMeters.z) *
        inverseTileSpanPerMeter;

    const float rawFineWeight = 1.0 - smoothstep(0.025, 0.068, isotropicTextureFootprint);
    const float midRangeRise = smoothstep(0.022, 0.088, isotropicTextureFootprint);
    const float rawMacroWeight =
        midRangeRise * lerp(1.0, 0.34, smoothstep(0.28, 0.78, isotropicTextureFootprint));
    const float rawBroadWeight = smoothstep(0.072, 0.30, isotropicTextureFootprint) * 0.78;
    const float inverseTierWeightSum = 1.0 / max(rawFineWeight + rawMacroWeight + rawBroadWeight, 1.0e-4);
    const half fineTierWeight = half(rawFineWeight * inverseTierWeightSum);
    const half macroTierWeight = half(rawMacroWeight * inverseTierWeightSum);
    const half broadTierWeight = half(rawBroadWeight * inverseTierWeightSum);

    const bool keepBeddedCliffsLevel = (beddingOrientationStrength > half(0.25h));
    const float2 macroCliffRotation = float2(1.0, 0.0);
    const float2 broadCliffRotation = keepBeddedCliffsLevel ? float2(1.0, 0.0) : float2(-0.60, 0.80);

    half3 accumulatedLinearAlbedo = half3(0.0h, 0.0h, 0.0h);
    half accumulatedHeight = half(0.0h);
    half accumulatedRoughness = half(0.0h);
    half accumulatedOcclusion = half(0.0h);
    half3 accumulatedChartGradient = half3(0.0h, 0.0h, 0.0h);
    half accumulatedWeight = half(0.0h);

    if (fineTierWeight > half(0.02h)) {
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, referenceTintHalf,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, fineDetailFrequencyScale,
            float2(1.0, 0.0), float2(1.0, 0.0), float2(0.0, 0.0), half(1.0h), fineTierWeight, allowStochasticTiling, 101u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }
    if (macroTierWeight > half(0.02h)) {
        const half macroSlopeGain = half(lerp(0.18, 4.35, midRangeRise));
        const bool macroStochastic = allowStochasticTiling && (macroTierWeight >= half(0.28h));
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, referenceTintHalf,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, 0.195, macroCliffRotation,
            float2(0.80, 0.60), float2(0.37, 0.71), macroSlopeGain, macroTierWeight, macroStochastic, 409u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }
    if (broadTierWeight > half(0.02h)) {
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, referenceTintHalf,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, 0.036, broadCliffRotation,
            float2(-0.60, 0.80), float2(0.63, 0.19), half(0.78h), broadTierWeight, false, 823u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }

    const half inverseWeight = half(1.0h) / max(accumulatedWeight, half(1.0e-3h));
    const half3 bakedLinearAlbedo = accumulatedLinearAlbedo * inverseWeight;
    const half3 safeReferenceTint = max(referenceTintHalf, half3(0.025h, 0.025h, 0.025h));
    const half3 rawRelativeScale = clamp(bakedLinearAlbedo / safeReferenceTint, half3(0.54h, 0.54h, 0.54h),
                                         half3(1.52h, 1.52h, 1.52h));
    const half contrastBlend = half(saturate(albedoContrastAmplitude * 4.5));

    TriplanarProceduralPbrSample result;
    result.relativeMineralAlbedoScale = float3(lerp(half3(1.0h, 1.0h, 1.0h), rawRelativeScale, contrastBlend));
    result.chartSpaceHeightGradient =
        float3(accumulatedChartGradient * (inverseWeight * half(lerp(0.78, 1.18, reliefAmplitude))));
    result.microHeight = float(saturate(accumulatedHeight * inverseWeight));
    result.bakedRoughness = float(clamp(accumulatedRoughness * inverseWeight, half(0.08h), half(0.98h)));
    result.cavityAmbientOcclusion = float(clamp(accumulatedOcclusion * inverseWeight, half(0.44h), half(1.0h)));
    return result;
}
