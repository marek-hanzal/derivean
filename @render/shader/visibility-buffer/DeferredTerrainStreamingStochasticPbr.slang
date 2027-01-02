// Register-compact native-fp16 streaming Deliot & Heitz (2019) stochastic PBR sampling and horizontal-plane tier
// helpers shared across specialized low-VGPR deferred surface tile PSOs (<= 250 lines, zero code clones).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrTriplanarSampling.slang"

struct ProceduralPbrTierWeights {
    half fineTierWeight;
    half macroTierWeight;
    half broadTierWeight;
    half midRangeRise;
};

ProceduralPbrTierWeights evaluateProceduralPbrTierWeights(float isotropicTextureFootprint) {
    const float rawFineWeight = 1.0 - smoothstep(0.025, 0.068, isotropicTextureFootprint);
    const float midRangeRise = smoothstep(0.022, 0.088, isotropicTextureFootprint);
    const float rawMacroWeight =
        midRangeRise * lerp(1.0, 0.34, smoothstep(0.28, 0.78, isotropicTextureFootprint));
    const float rawBroadWeight = smoothstep(0.072, 0.30, isotropicTextureFootprint) * 0.78;
    const float inverseTierWeightSum = 1.0 / max(rawFineWeight + rawMacroWeight + rawBroadWeight, 1.0e-4);

    ProceduralPbrTierWeights weights;
    weights.fineTierWeight = half(rawFineWeight * inverseTierWeightSum);
    weights.macroTierWeight = half(rawMacroWeight * inverseTierWeightSum);
    weights.broadTierWeight = half(rawBroadWeight * inverseTierWeightSum);
    weights.midRangeRise = half(midRangeRise);
    return weights;
}

TriplanarProceduralPbrSample finalizeStreamingProceduralPbrSample(
    half3 accumulatedLinearAlbedo, half accumulatedHeight, half accumulatedRoughness, half accumulatedOcclusion,
    half3 accumulatedChartGradient, half accumulatedWeight, half3 mineralogyReferenceTint, half albedoContrastAmplitude,
    half reliefAmplitude
) {
    const half inverseWeight = half(1.0h) / max(accumulatedWeight, half(1.0e-3h));
    const half3 bakedLinearAlbedo = accumulatedLinearAlbedo * inverseWeight;
    const half3 safeReferenceTint = max(mineralogyReferenceTint, half3(0.025h, 0.025h, 0.025h));
    const half3 rawRelativeScale =
        clamp(bakedLinearAlbedo / safeReferenceTint, half3(0.54h, 0.54h, 0.54h), half3(1.52h, 1.52h, 1.52h));

    TriplanarProceduralPbrSample result;
    result.relativeMineralAlbedoScale =
        float3(lerp(half3(1.0h, 1.0h, 1.0h), rawRelativeScale, saturate(albedoContrastAmplitude * half(4.5h))));
    result.chartSpaceHeightGradient =
        float3(accumulatedChartGradient * (inverseWeight * lerp(half(0.78h), half(1.18h), reliefAmplitude)));
    result.microHeight = float(saturate(accumulatedHeight * inverseWeight));
    result.bakedRoughness = float(clamp(accumulatedRoughness * inverseWeight, half(0.08h), half(0.98h)));
    result.cavityAmbientOcclusion = float(clamp(accumulatedOcclusion * inverseWeight, half(0.44h), half(1.0h)));
    return result;
}

void accumulateStreamingStochasticCornerTap(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 baseTextureCoordinates, float2 gradientX, float2 gradientY, int2 latticeVertex, uint layerSalt,
    float verticalOffsetScale, half initialCornerWeight, inout half3 weightedAlbedoInOut,
    inout half weightedHeightInOut, inout half weightedRoughnessInOut, inout half weightedOcclusionInOut,
    inout half2 weightedSlopeInOut, inout half totalWeightInOut, inout half totalWeightSquaredInOut
) {
    if (initialCornerWeight <= half(0.065h)) {
        return;
    }
    const float2 tapCoordinates =
        baseTextureCoordinates + hashStochasticTriangleVertexOffset(latticeVertex, layerSalt, verticalOffsetScale);
    const StochasticProceduralPbrTapSample tap = sampleDirectProceduralPbrLayer(
        albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
    const half effectiveWeight = initialCornerWeight * lerp(half(0.55h), half(1.35h), tap.microHeight);
    weightedAlbedoInOut += tap.linearAlbedo * effectiveWeight;
    weightedHeightInOut += tap.microHeight * effectiveWeight;
    weightedRoughnessInOut += tap.perceptualRoughness * effectiveWeight;
    weightedOcclusionInOut += tap.cavityAmbientOcclusion * effectiveWeight;
    weightedSlopeInOut += tap.tangentSlope * effectiveWeight;
    totalWeightInOut += effectiveWeight;
    totalWeightSquaredInOut += effectiveWeight * effectiveWeight;
}

// Register-compact native-fp16 streaming Deliot & Heitz (2019) stochastic lookup (frees peak VGPRs vs 3 live structs).
StochasticProceduralPbrTapSample sampleStreamingStochasticPbrLayer(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 textureCoordinates, float2 gradientX, float2 gradientY, half3 referenceMeanLinearAlbedo,
    float verticalOffsetScale, half varianceContrastStrength, uint saltOffset
) {
    const float2 scaledCoordinates = textureCoordinates * 1.7320508;
    const float2 skewedCoordinates = float2(
        scaledCoordinates.x - 0.57735027 * scaledCoordinates.y, 1.15470054 * scaledCoordinates.y);
    const float2 cellOrigin = floor(skewedCoordinates);
    const float2 cellFraction = skewedCoordinates - cellOrigin;
    const float fractionSum = cellFraction.x + cellFraction.y;

    const bool lowerTriangle = fractionSum < 1.0;
    const int2 baseCell = int2(cellOrigin);
    const int2 vertexOne = lowerTriangle ? baseCell : (baseCell + int2(1, 1));
    const int2 vertexTwo = baseCell + int2(1, 0);
    const int2 vertexThree = baseCell + int2(0, 1);
    const float3 rawWeights = lowerTriangle
        ? float3(1.0 - fractionSum, cellFraction.x, cellFraction.y)
        : float3(fractionSum - 1.0, 1.0 - cellFraction.y, 1.0 - cellFraction.x);

    const float weightSharpness = lerp(2.6, 5.2, saturate((float(varianceContrastStrength) - 0.72) / 0.26));
    const float3 sharpenedWeights = pow(max(rawWeights, float3(1.0e-6, 1.0e-6, 1.0e-6)), float3(weightSharpness));
    const half3 initialWeights =
        half3(sharpenedWeights / max(sharpenedWeights.x + sharpenedWeights.y + sharpenedWeights.z, 1.0e-5));
    const uint layerSalt = uint(max(cacheLayerIndex, 0.0)) * 977u + saltOffset;

    half3 weightedAlbedo = half3(0.0h, 0.0h, 0.0h);
    half weightedHeight = half(0.0h);
    half weightedRoughness = half(0.0h);
    half weightedOcclusion = half(0.0h);
    half2 weightedSlope = half2(0.0h, 0.0h);
    half totalWeight = half(0.0h);
    half totalWeightSquared = half(0.0h);
    accumulateStreamingStochasticCornerTap(
        albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinates, gradientX, gradientY,
        vertexOne, layerSalt, verticalOffsetScale, initialWeights.x, weightedAlbedo, weightedHeight, weightedRoughness,
        weightedOcclusion, weightedSlope, totalWeight, totalWeightSquared);
    accumulateStreamingStochasticCornerTap(
        albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinates, gradientX, gradientY,
        vertexTwo, layerSalt, verticalOffsetScale, initialWeights.y, weightedAlbedo, weightedHeight, weightedRoughness,
        weightedOcclusion, weightedSlope, totalWeight, totalWeightSquared);
    accumulateStreamingStochasticCornerTap(
        albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinates, gradientX, gradientY,
        vertexThree, layerSalt, verticalOffsetScale, initialWeights.z, weightedAlbedo, weightedHeight,
        weightedRoughness, weightedOcclusion, weightedSlope, totalWeight, totalWeightSquared);

    const half inverseTotalWeight = half(1.0h) / max(totalWeight, half(1.0e-3h));
    const half3 blendedLinearAlbedo = weightedAlbedo * inverseTotalWeight;
    const half blendedHeight = weightedHeight * inverseTotalWeight;
    const half weightNormSquared = totalWeightSquared * (inverseTotalWeight * inverseTotalWeight);
    const half varianceScale = clamp(rsqrt(max(weightNormSquared, half(0.14h))), half(1.0h), half(1.56h));
    const half contrastRestore = lerp(half(1.0h), varianceScale, saturate(varianceContrastStrength));
    const half3 meanAlbedo =
        clamp(referenceMeanLinearAlbedo, half3(0.01h, 0.01h, 0.01h), half3(0.96h, 0.96h, 0.96h));

    StochasticProceduralPbrTapSample result;
    result.linearAlbedo = clamp(meanAlbedo + (blendedLinearAlbedo - meanAlbedo) * contrastRestore,
                                half3(0.006h, 0.006h, 0.006h), half3(0.97h, 0.97h, 0.97h));
    result.microHeight = saturate(half(0.5h) + (blendedHeight - half(0.5h)) * contrastRestore);
    result.perceptualRoughness = clamp(weightedRoughness * inverseTotalWeight, half(0.08h), half(0.98h));
    result.cavityAmbientOcclusion = clamp(weightedOcclusion * inverseTotalWeight, half(0.42h), half(1.0h));
    result.tangentSlope = (weightedSlope * inverseTotalWeight) * contrastRestore;
    return result;
}

void accumulateHorizontalPlanePbrTier(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 scaledGroundCoordinates, float2 groundFootprintPair, half3 referenceMeanLinearAlbedo,
    half beddingOrientationStrength, half horizontalReliefRetention, half stochasticBlendContrast,
    float scaleMultiplier, float2 groundRotationCosineSine, float2 planeTextureOffset, half slopeGain,
    half tierWeight, bool useStochasticTiling, uint tierSaltOffset, inout half3 accumulatedLinearAlbedoInOut,
    inout half accumulatedHeightInOut, inout half accumulatedRoughnessInOut, inout half accumulatedOcclusionInOut,
    inout half3 accumulatedChartGradientInOut, inout half accumulatedWeightInOut
) {
    const float groundCosine = groundRotationCosineSine.x;
    const float groundSine = groundRotationCosineSine.y;
    const half groundCosineHalf = half(groundCosine);
    const half groundSineHalf = half(groundSine);
    const float2 groundGradientX = float2(groundCosine, groundSine) * (groundFootprintPair.x * scaleMultiplier);
    const float2 groundGradientY = float2(-groundSine, groundCosine) * (groundFootprintPair.y * scaleMultiplier);
    const float2 textureCoordinates =
        float2(groundCosine * scaledGroundCoordinates.x - groundSine * scaledGroundCoordinates.y,
               groundSine * scaledGroundCoordinates.x + groundCosine * scaledGroundCoordinates.y) *
            scaleMultiplier +
        planeTextureOffset;
    const StochasticProceduralPbrTapSample horizontalTap = useStochasticTiling
        ? sampleStreamingStochasticPbrLayer(
              albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinates, groundGradientX,
              groundGradientY, referenceMeanLinearAlbedo, 1.0, stochasticBlendContrast, tierSaltOffset + 313u)
        : sampleDirectProceduralPbrLayer(
              albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, textureCoordinates, groundGradientX,
              groundGradientY);
    const half2 slopeTexture =
        half2(groundCosineHalf * horizontalTap.tangentSlope.x + groundSineHalf * horizontalTap.tangentSlope.y,
              -groundSineHalf * horizontalTap.tangentSlope.x + groundCosineHalf * horizontalTap.tangentSlope.y) *
        (min(slopeGain, half(1.05h)) * horizontalReliefRetention);
    const half clampedBedding = saturate(beddingOrientationStrength);
    const half3 groundLinearAlbedo =
        lerp(horizontalTap.linearAlbedo, referenceMeanLinearAlbedo, half(0.56h) * clampedBedding);
    accumulatedLinearAlbedoInOut += groundLinearAlbedo * tierWeight;
    accumulatedHeightInOut += horizontalTap.microHeight * tierWeight;
    accumulatedRoughnessInOut += horizontalTap.perceptualRoughness * tierWeight;
    accumulatedOcclusionInOut +=
        lerp(half(1.0h), horizontalTap.cavityAmbientOcclusion, lerp(half(0.76h), half(0.38h), clampedBedding)) *
        tierWeight;
    accumulatedChartGradientInOut += half3(slopeTexture.x, half(0.0h), slopeTexture.y) * tierWeight;
    accumulatedWeightInOut += tierWeight;
}

TriplanarProceduralPbrSample sampleCachedProceduralPbrHorizontalPlane(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float4 samplingControls, float2 materialHorizontalMeters,
    float horizontalFootprintMeters, float isotropicFootprintMeters, float grazingAnisotropyScale,
    bool allowStochasticTiling
) {
    const half beddingOrientationStrength = half(saturate(samplingControls.x));
    const float fineDetailFrequencyScale = clamp(samplingControls.y, 1.0, 2.2);
    const half horizontalReliefRetention = half(clamp(samplingControls.z, 0.62, 0.96));
    const half stochasticBlendContrast = half(clamp(samplingControls.w, 0.65, 1.0));
    const half3 referenceTintHalf = half3(clamp(mineralogyReferenceTint, float3(0.005), float3(1.0)));

    const float horizontalTextureFootprint = max(horizontalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float isotropicTextureFootprint = max(isotropicFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float boundedGrazingScale = clamp(grazingAnisotropyScale, 1.0, 4.0);
    const float grazingMinorLift = lerp(1.0, 1.18, smoothstep(1.20, 3.0, boundedGrazingScale)) * 1.06;
    const float2 groundFootprintPair = float2(
        isotropicTextureFootprint * grazingMinorLift,
        min(max(horizontalTextureFootprint * 1.06, isotropicTextureFootprint * boundedGrazingScale * 1.06),
            isotropicTextureFootprint * 6.0));
    const float2 scaledGroundCoordinates = materialHorizontalMeters * inverseTileSpanPerMeter;
    const ProceduralPbrTierWeights tierWeights = evaluateProceduralPbrTierWeights(isotropicTextureFootprint);

    half3 accumulatedLinearAlbedo = half3(0.0h, 0.0h, 0.0h);
    half accumulatedHeight = half(0.0h);
    half accumulatedRoughness = half(0.0h);
    half accumulatedOcclusion = half(0.0h);
    half3 accumulatedChartGradient = half3(0.0h, 0.0h, 0.0h);
    half accumulatedWeight = half(0.0h);

    if (tierWeights.fineTierWeight > half(0.02h)) {
        accumulateHorizontalPlanePbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, scaledGroundCoordinates,
            groundFootprintPair, referenceTintHalf, beddingOrientationStrength, horizontalReliefRetention,
            stochasticBlendContrast, fineDetailFrequencyScale, float2(1.0, 0.0), float2(0.0, 0.0), half(1.0h),
            tierWeights.fineTierWeight, allowStochasticTiling, 101u, accumulatedLinearAlbedo, accumulatedHeight,
            accumulatedRoughness, accumulatedOcclusion, accumulatedChartGradient, accumulatedWeight);
    } else if (tierWeights.broadTierWeight > half(0.02h)) {
        accumulateHorizontalPlanePbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, scaledGroundCoordinates,
            groundFootprintPair, referenceTintHalf, beddingOrientationStrength, horizontalReliefRetention,
            stochasticBlendContrast, 0.036, float2(-0.60, 0.80), float2(0.63, 0.19), half(0.78h),
            tierWeights.broadTierWeight, false, 823u, accumulatedLinearAlbedo, accumulatedHeight,
            accumulatedRoughness, accumulatedOcclusion, accumulatedChartGradient, accumulatedWeight);
    }
    if (tierWeights.macroTierWeight > half(0.02h)) {
        accumulateHorizontalPlanePbrTier(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, scaledGroundCoordinates,
            groundFootprintPair, referenceTintHalf, beddingOrientationStrength, horizontalReliefRetention,
            stochasticBlendContrast, 0.195, float2(0.80, 0.60), float2(0.37, 0.71),
            lerp(half(0.18h), half(4.35h), tierWeights.midRangeRise), tierWeights.macroTierWeight,
            allowStochasticTiling && (tierWeights.macroTierWeight >= half(0.28h)), 409u, accumulatedLinearAlbedo,
            accumulatedHeight, accumulatedRoughness, accumulatedOcclusion, accumulatedChartGradient, accumulatedWeight);
    }

    return finalizeStreamingProceduralPbrSample(
        accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
        accumulatedChartGradient, accumulatedWeight, referenceTintHalf, half(albedoContrastAmplitude),
        half(reliefAmplitude));
}
