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
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray, float cacheLayerIndex,
    float3 prunedWeights, float3 scaledGroundPosition, float3 scaledCliffPosition, float2 cliffFootprintPair,
    float2 groundFootprintPair, float3 referenceMeanLinearAlbedo, float beddingOrientationStrength,
    float horizontalReliefRetention, float stochasticBlendContrast, float scaleMultiplier, float2 cliffRotationCosineSine,
    float2 groundRotationCosineSine, float2 planeTextureOffset, float slopeGain, float tierWeight,
    bool useStochasticTiling, uint tierSaltOffset, inout float3 accumulatedLinearAlbedoInOut,
    inout float accumulatedHeightInOut, inout float accumulatedRoughnessInOut, inout float accumulatedOcclusionInOut,
    inout float3 accumulatedChartGradientInOut, inout float accumulatedWeightInOut
) {
    const float cliffCosine = cliffRotationCosineSine.x;
    const float cliffSine = cliffRotationCosineSine.y;
    const float groundCosine = groundRotationCosineSine.x;
    const float groundSine = groundRotationCosineSine.y;
    const float2 cliffGradientX = float2(cliffCosine, cliffSine) * (cliffFootprintPair.x * scaleMultiplier);
    const float2 cliffGradientY = float2(-cliffSine, cliffCosine) * (cliffFootprintPair.y * scaleMultiplier);
    const float2 groundGradientX = float2(groundCosine, groundSine) * (groundFootprintPair.x * scaleMultiplier);
    const float2 groundGradientY = float2(-groundSine, groundCosine) * (groundFootprintPair.y * scaleMultiplier);
    // Preserve strictly level horizontal strata coherence on bedded steep walls (zero vertical stochastic smear)
    // while applying full 2D horizontal + vertical Deliot-Heitz offsets on non-bedded rock and flat ground.
    const float cliffVerticalStochasticScale = 1.0 - saturate(beddingOrientationStrength);

    // X-facing cliff walls (YZ plane: u = z, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.x > 0.0) {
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
        const float2 slopeTextureX =
            float2(cliffCosine * tapX.tangentSlope.x + cliffSine * tapX.tangentSlope.y,
                   -cliffSine * tapX.tangentSlope.x + cliffCosine * tapX.tangentSlope.y) *
            slopeGain;
        const float weightX = prunedWeights.x * tierWeight;
        accumulatedLinearAlbedoInOut += tapX.linearAlbedo * weightX;
        accumulatedHeightInOut += tapX.microHeight * weightX;
        accumulatedRoughnessInOut += tapX.perceptualRoughness * weightX;
        accumulatedOcclusionInOut += tapX.cavityAmbientOcclusion * weightX;
        accumulatedChartGradientInOut += float3(0.0, slopeTextureX.y, slopeTextureX.x) * weightX;
        accumulatedWeightInOut += weightX;
    }

    // Y-facing horizontal surfaces (XZ plane: full 2D Deliot-Heitz stochastic tiling without sine wobble).
    if (prunedWeights.y > 0.0) {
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
        const float2 slopeTextureY =
            float2(groundCosine * tapY.tangentSlope.x + groundSine * tapY.tangentSlope.y,
                   -groundSine * tapY.tangentSlope.x + groundCosine * tapY.tangentSlope.y) *
            (min(slopeGain, 1.05) * horizontalReliefRetention);
        const float weightY = prunedWeights.y * tierWeight;
        // Horizontal plateau caps retain crisp weathered mineral grain and micro-texture while tempering vertical-band
        // contrast on strongly bedded strata (keeping flat strata mean luminance unbiased vs unbedded bedrock).
        const float3 groundLinearAlbedo =
            lerp(tapY.linearAlbedo, referenceMeanLinearAlbedo, 0.56 * saturate(beddingOrientationStrength));
        accumulatedLinearAlbedoInOut += groundLinearAlbedo * weightY;
        accumulatedHeightInOut += tapY.microHeight * weightY;
        accumulatedRoughnessInOut += tapY.perceptualRoughness * weightY;
        accumulatedOcclusionInOut +=
            lerp(1.0, tapY.cavityAmbientOcclusion, lerp(0.76, 0.38, saturate(beddingOrientationStrength))) * weightY;
        accumulatedChartGradientInOut += float3(slopeTextureY.x, 0.0, slopeTextureY.y) * weightY;
        accumulatedWeightInOut += weightY;
    }

    // Z-facing cliff walls (XY plane: u = x, v = strata-aligned vertical so bedding tracks dipping strata).
    if (prunedWeights.z > 0.0) {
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
        const float2 slopeTextureZ =
            float2(cliffCosine * tapZ.tangentSlope.x + cliffSine * tapZ.tangentSlope.y,
                   -cliffSine * tapZ.tangentSlope.x + cliffCosine * tapZ.tangentSlope.y) *
            slopeGain;
        const float weightZ = prunedWeights.z * tierWeight;
        accumulatedLinearAlbedoInOut += tapZ.linearAlbedo * weightZ;
        accumulatedHeightInOut += tapZ.microHeight * weightZ;
        accumulatedRoughnessInOut += tapZ.perceptualRoughness * weightZ;
        accumulatedOcclusionInOut += tapZ.cavityAmbientOcclusion * weightZ;
        accumulatedChartGradientInOut += float3(slopeTextureZ.x, slopeTextureZ.y, 0.0) * weightZ;
        accumulatedWeightInOut += weightZ;
    }
}

// Samples one cached 512x512 Toksvig-mipmapped PBR layer via dual-scale Deliot & Heitz (2019) stochastic triplanar
// sampling: crisp fine Mip-0 micro-grain paired with subtle close-up macro tonal/structural breakup and seamless
// handoff into Band B/C macro and broad stochastic scales.
TriplanarProceduralPbrSample sampleCachedProceduralPbrTriplanar(
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray, float cacheLayerIndex,
    float inverseTileSpanPerMeter, float reliefAmplitude, float albedoContrastAmplitude,
    float3 mineralogyReferenceTint, float4 samplingControls, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, float stratigraphicDipExposure, float3 surfaceNormalChartUnit,
    float horizontalFootprintMeters, float verticalFootprintMeters, float isotropicFootprintMeters,
    float grazingAnisotropyScale = 1.0
) {
    const float3 absoluteNormal = abs(surfaceNormalChartUnit);
    const float3 sharpWeights = pow(max(absoluteNormal, float3(1.0e-4)), float3(5.0, 5.0, 5.0));
    const float weightSum = max(sharpWeights.x + sharpWeights.y + sharpWeights.z, 1.0e-5);
    const float3 blendWeights = sharpWeights / weightSum;
    const float3 prunedWeights = max(blendWeights - float3(0.035, 0.035, 0.035), float3(0.0, 0.0, 0.0));

    const float beddingOrientationStrength = saturate(samplingControls.x);
    const float fineDetailFrequencyScale = clamp(samplingControls.y, 1.0, 2.2);
    const float horizontalReliefRetention = clamp(samplingControls.z, 0.62, 0.96);
    const float stochasticBlendContrast = clamp(samplingControls.w, 0.65, 1.0);

    const float horizontalTextureFootprint = max(horizontalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float verticalTextureFootprint = max(verticalFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float isotropicTextureFootprint = max(isotropicFootprintMeters * inverseTileSpanPerMeter, 1.0e-4);
    const float boundedGrazingScale = clamp(grazingAnisotropyScale, 1.0, 4.0);
    // pixelConeRadiusMeters is full 1.0x pixel width; keep minor-axis filter tight for crisp 8x anisotropic Mip 0/1.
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

    // Dual-scale close-up pairing: crisp Mip-0 fine grain + gentle macro tonal variation across close/near terrain
    // (0..70 m), smoothly handing off into mid-range macro cleavage/strata & broad stochastic tiers across Band B/C.
    const float rawFineWeight = 1.0 - smoothstep(0.030, 0.105, isotropicTextureFootprint);
    const float midRangeRise = smoothstep(0.022, 0.088, isotropicTextureFootprint);
    const float rawMacroWeight =
        lerp(0.18, 1.00, midRangeRise) * lerp(1.0, 0.34, smoothstep(0.28, 0.78, isotropicTextureFootprint));
    const float rawBroadWeight = smoothstep(0.065, 0.34, isotropicTextureFootprint) * 0.76;
    const float inverseTierWeightSum = 1.0 / max(rawFineWeight + rawMacroWeight + rawBroadWeight, 1.0e-4);
    const float fineTierWeight = rawFineWeight * inverseTierWeightSum;
    const float macroTierWeight = rawMacroWeight * inverseTierWeightSum;
    const float broadTierWeight = rawBroadWeight * inverseTierWeightSum;

    // Keep macro cliffs upright (vertical columnar cleavage & level horizontal strata; stochastic tiling kills grids).
    const bool keepBeddedCliffsLevel = (beddingOrientationStrength > 0.25);
    const float2 macroCliffRotation = float2(1.0, 0.0);
    const float2 broadCliffRotation = keepBeddedCliffsLevel ? float2(1.0, 0.0) : float2(-0.60, 0.80);

    float3 accumulatedLinearAlbedo = float3(0.0, 0.0, 0.0);
    float accumulatedHeight = 0.0;
    float accumulatedRoughness = 0.0;
    float accumulatedOcclusion = 0.0;
    float3 accumulatedChartGradient = float3(0.0, 0.0, 0.0);
    float accumulatedWeight = 0.0;

    if (fineTierWeight > 0.01) {
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, mineralogyReferenceTint,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, fineDetailFrequencyScale,
            float2(1.0, 0.0), float2(1.0, 0.0), float2(0.0, 0.0), 1.0, fineTierWeight, true, 101u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }
    if (macroTierWeight > 0.01) {
        // Keep close-up macro normal slope gentle (0.18) so spheres/slabs stay free of broad pillow blobs while
        // mid-range cliffs (15..120 m) express crisp planar cleavage blocks and stepped sedimentary strata.
        const float macroSlopeGain = lerp(0.18, 4.35, midRangeRise);
        const bool macroStochastic = (macroTierWeight >= 0.24);
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, mineralogyReferenceTint,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, 0.195, macroCliffRotation,
            float2(0.80, 0.60), float2(0.37, 0.71), macroSlopeGain, macroTierWeight, macroStochastic, 409u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }
    if (broadTierWeight > 0.01) {
        const bool broadStochastic = (broadTierWeight >= 0.30);
        accumulateSingleScaleTriplanarPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, prunedWeights, scaledGroundPosition,
            scaledCliffPosition, cliffFootprintPair, groundFootprintPair, mineralogyReferenceTint,
            beddingOrientationStrength, horizontalReliefRetention, stochasticBlendContrast, 0.036, broadCliffRotation,
            float2(-0.60, 0.80), float2(0.63, 0.19), 0.78, broadTierWeight, broadStochastic, 823u,
            accumulatedLinearAlbedo, accumulatedHeight, accumulatedRoughness, accumulatedOcclusion,
            accumulatedChartGradient, accumulatedWeight);
    }

    const float inverseWeight = 1.0 / max(accumulatedWeight, 1.0e-4);
    const float3 bakedLinearAlbedo = accumulatedLinearAlbedo * inverseWeight;
    const float3 safeReferenceTint = max(mineralogyReferenceTint, float3(0.025, 0.025, 0.025));
    const float3 rawRelativeScale = clamp(bakedLinearAlbedo / safeReferenceTint, float3(0.54), float3(1.52));
    const float contrastBlend = saturate(albedoContrastAmplitude * 4.5);

    TriplanarProceduralPbrSample result;
    result.relativeMineralAlbedoScale = lerp(float3(1.0, 1.0, 1.0), rawRelativeScale, contrastBlend);
    // Relief amplitude is already physically baked into the cached tangent normal; avoid double attenuation.
    result.chartSpaceHeightGradient = accumulatedChartGradient * (inverseWeight * lerp(0.78, 1.18, reliefAmplitude));
    result.microHeight = saturate(accumulatedHeight * inverseWeight);
    result.bakedRoughness = clamp(accumulatedRoughness * inverseWeight, 0.08, 0.98);
    result.cavityAmbientOcclusion = clamp(accumulatedOcclusion * inverseWeight, 0.44, 1.0);
    return result;
}
