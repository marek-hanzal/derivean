// Metal TBDR-optimized symmetric biplanar sampling, smooth fine-to-macro distance handoff, depth-free 3-step
// micro-parallax, and 2-tap height micro-shadowing for the 7-layer 512x512 baked geological detail Texture2DArray pairs.
#pragma once

#include "planet-surface/SurfaceDetailCoordinateFrame.slang"

struct BakedSurfaceDetailSample {
    float3 normalTiltChart;
    float height;
    float cavityAmbientOcclusion;
    float albedoModulation;
    float roughnessOffset;
    float toksvigVariance;
    float edgeWear;
};

BakedSurfaceDetailSample makeNeutralBakedSurfaceDetailSample() {
    BakedSurfaceDetailSample sample = {float3(0.0, 0.0, 0.0), 0.5, 1.0, 0.5, 0.5, 0.0, 0.0};
    return sample;
}

BakedSurfaceDetailSample decodePreparedDetailSample(
    float4 normalHeightCavity, float4 materialDetail, float3 tangentHorizontal, float3 tangentVertical,
    float rotationCosine, float rotationSine, uint orientation
) {
    const float normalX = normalHeightCavity.r * 2.0 - 1.0;
    const float normalY = normalHeightCavity.g * 2.0 - 1.0;
    const float inverseNormalZ = rsqrt(max(1.0 - normalX * normalX - normalY * normalY, 0.04));
    const float2 baseSlope = applyStochasticOrientation(float2(normalX, normalY) * inverseNormalZ, orientation, true);
    const float tiltHorizontal = baseSlope.x * rotationCosine + baseSlope.y * rotationSine;
    const float tiltVertical = -baseSlope.x * rotationSine + baseSlope.y * rotationCosine;
    BakedSurfaceDetailSample sample = {
        tiltHorizontal * tangentHorizontal + tiltVertical * tangentVertical,
        normalHeightCavity.b,
        normalHeightCavity.a,
        materialDetail.r,
        materialDetail.g,
        materialDetail.b,
        materialDetail.a,
    };
    return sample;
}

BakedSurfaceDetailSample sampleDetailLayerAtLevel(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, float2 coordinate, float layerIndex,
    float mipLevel, float3 tangentHorizontal, float3 tangentVertical, float rotationCosine, float rotationSine,
    uint orientation
) {
    return decodePreparedDetailSample(
        normalHeightCavityArray.SampleLevel(float3(coordinate, layerIndex), mipLevel),
        materialDetailArray.SampleLevel(float3(coordinate, layerIndex), mipLevel),
        tangentHorizontal, tangentVertical, rotationCosine, rotationSine, orientation);
}

BakedSurfaceDetailSample sampleDetailLayerWithDerivatives(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, float2 coordinate, float layerIndex,
    float2 derivativeX, float2 derivativeY, float3 tangentHorizontal, float3 tangentVertical, float rotationCosine,
    float rotationSine, uint orientation
) {
    return decodePreparedDetailSample(
        normalHeightCavityArray.SampleGrad(float3(coordinate, layerIndex), derivativeX, derivativeY),
        materialDetailArray.SampleGrad(float3(coordinate, layerIndex), derivativeX, derivativeY),
        tangentHorizontal, tangentVertical, rotationCosine, rotationSine, orientation);
}

void blendPreparedDetailSampleChannels(inout BakedSurfaceDetailSample destination, BakedSurfaceDetailSample source,
                                       float weight, float contrastGain) {
    const float destinationWeight = 1.0 - weight;
    destination.normalTiltChart =
        (destination.normalTiltChart * destinationWeight + source.normalTiltChart * weight) * contrastGain;
    destination.height =
        saturate(0.5 + ((destination.height * destinationWeight + source.height * weight) - 0.5) * contrastGain);
    destination.albedoModulation = saturate(
        0.5 + ((destination.albedoModulation * destinationWeight + source.albedoModulation * weight) - 0.5) *
                  contrastGain);
    destination.cavityAmbientOcclusion =
        destination.cavityAmbientOcclusion * destinationWeight + source.cavityAmbientOcclusion * weight;
    destination.roughnessOffset = destination.roughnessOffset * destinationWeight + source.roughnessOffset * weight;
    destination.toksvigVariance = destination.toksvigVariance * destinationWeight + source.toksvigVariance * weight;
    destination.edgeWear = destination.edgeWear * destinationWeight + source.edgeWear * weight;
}

BakedSurfaceDetailSample fadeMacroDetailSampleToNeutral(BakedSurfaceDetailSample macroSample, float macroWeight) {
    BakedSurfaceDetailSample faded = {
        macroSample.normalTiltChart * (0.60 * macroWeight),
        lerp(0.5, macroSample.height, macroWeight),
        lerp(1.0, macroSample.cavityAmbientOcclusion, macroWeight),
        lerp(0.5, macroSample.albedoModulation, macroWeight),
        lerp(0.5, macroSample.roughnessOffset, macroWeight),
        macroSample.toksvigVariance * macroWeight,
        macroSample.edgeWear * (0.55 * macroWeight),
    };
    return faded;
}

BakedSurfaceDetailSample sampleSingleAxisDetailPlane(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, PreparedAxisDetailPlane plane,
    PreparedSurfaceDetailFrame frame, float layerIndex, float2 phaseOffsetCoordinate,
    float2 primaryParallaxOffsetCoordinate
) {
    if (frame.fineStochasticFade <= 1.0e-4) {
        const BakedSurfaceDetailSample macroSample = sampleDetailLayerAtLevel(
            normalHeightCavityArray, materialDetailArray, frac(plane.macroCoordinate + phaseOffsetCoordinate),
            layerIndex, plane.macroMipLevel, plane.tangentHorizontal, plane.tangentVertical, plane.macroCosine,
            plane.macroSine, 0u);
        return fadeMacroDetailSampleToNeutral(macroSample, frame.macroBlendWeight);
    }

    const uint primaryOrientation = plane.packedStochasticOrientations & 7u;
    const float2 primaryDerivativeX = applyStochasticOrientation(plane.fineDerivativeX, primaryOrientation, false);
    const float2 primaryDerivativeY = applyStochasticOrientation(plane.fineDerivativeY, primaryOrientation, false);
    const float2 fineCoordinate =
        frac(plane.primaryFineCoordinate + phaseOffsetCoordinate + primaryParallaxOffsetCoordinate);
    BakedSurfaceDetailSample result = sampleDetailLayerWithDerivatives(
        normalHeightCavityArray, materialDetailArray, fineCoordinate, layerIndex, primaryDerivativeX,
        primaryDerivativeY, plane.tangentHorizontal, plane.tangentVertical, 1.0, 0.0, primaryOrientation);

    if (plane.stochasticSecondaryWeight > 0.06) {
        const uint secondaryOrientation = (plane.packedStochasticOrientations >> 3u) & 7u;
        const float2 secondaryParallax = applyStochasticOrientation(
            applyStochasticOrientation(primaryParallaxOffsetCoordinate, primaryOrientation, true),
            secondaryOrientation, false);
        const float2 secondaryDerivativeX =
            applyStochasticOrientation(plane.fineDerivativeX, secondaryOrientation, false);
        const float2 secondaryDerivativeY =
            applyStochasticOrientation(plane.fineDerivativeY, secondaryOrientation, false);
        const float blendWeight = saturate((plane.stochasticSecondaryWeight - 0.06) * (1.0 / 0.88));
        const float contrastGain =
            min(rsqrt(max((1.0 - blendWeight) * (1.0 - blendWeight) + blendWeight * blendWeight, 0.5)), 1.28);
        const BakedSurfaceDetailSample secondarySample = sampleDetailLayerWithDerivatives(
            normalHeightCavityArray, materialDetailArray,
            frac(plane.secondaryFineCoordinate + phaseOffsetCoordinate + secondaryParallax), layerIndex,
            secondaryDerivativeX, secondaryDerivativeY, plane.tangentHorizontal, plane.tangentVertical, 1.0, 0.0,
            secondaryOrientation);
        blendPreparedDetailSampleChannels(result, secondarySample, blendWeight, contrastGain);
    }

    if (frame.macroBlendWeight > 0.005) {
        const BakedSurfaceDetailSample macroSample = sampleDetailLayerAtLevel(
            normalHeightCavityArray, materialDetailArray, frac(plane.macroCoordinate + phaseOffsetCoordinate),
            layerIndex, plane.macroMipLevel, plane.tangentHorizontal, plane.tangentVertical, plane.macroCosine,
            plane.macroSine, 0u);
        const float macroWeight = frame.macroBlendWeight;
        const float transitionToMacro = 1.0 - frame.fineStochasticFade;
        const float fineNormalRetention = max(1.0 - 0.35 * macroWeight - 0.65 * transitionToMacro, 0.0);
        const float fineEdgeWearRetention = max(1.0 - 0.30 * macroWeight - 0.70 * transitionToMacro, 0.0);
        result.normalTiltChart =
            result.normalTiltChart * fineNormalRetention + macroSample.normalTiltChart * (0.60 * macroWeight);
        result.height = lerp(result.height, macroSample.height, 0.55 * macroWeight + 0.45 * transitionToMacro);
        result.cavityAmbientOcclusion = lerp(
            result.cavityAmbientOcclusion, macroSample.cavityAmbientOcclusion,
            0.70 * macroWeight + 0.30 * transitionToMacro);
        result.albedoModulation =
            lerp(result.albedoModulation, macroSample.albedoModulation, 0.65 * macroWeight + 0.35 * transitionToMacro);
        result.roughnessOffset =
            lerp(result.roughnessOffset, macroSample.roughnessOffset, 0.60 * macroWeight + 0.40 * transitionToMacro);
        result.toksvigVariance =
            lerp(result.toksvigVariance, macroSample.toksvigVariance, 0.50 * macroWeight + 0.50 * transitionToMacro);
        result.edgeWear = max(result.edgeWear * fineEdgeWearRetention, macroSample.edgeWear * 0.55);
    }
    return result;
}

BakedSurfaceDetailSample samplePreparedDetailLayer(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, PreparedSurfaceDetailFrame frame,
    float layerIndex, float2 phaseOffsetCoordinate, float2 parallaxOffsetCoordinate
) {
    if (frame.fineStochasticFade <= 1.0e-4 && frame.macroBlendWeight <= 0.005) {
        return makeNeutralBakedSurfaceDetailSample();
    }
    BakedSurfaceDetailSample result = sampleSingleAxisDetailPlane(
        normalHeightCavityArray, materialDetailArray, frame.majorPlane, frame, layerIndex, phaseOffsetCoordinate,
        parallaxOffsetCoordinate);
    if (frame.minorPlaneWeight > 0.005) {
        const BakedSurfaceDetailSample minorResult = sampleSingleAxisDetailPlane(
            normalHeightCavityArray, materialDetailArray, frame.minorPlane, frame, layerIndex, phaseOffsetCoordinate,
            float2(0.0, 0.0));
        blendPreparedDetailSampleChannels(result, minorResult, frame.minorPlaneWeight, 1.0);
    }
    return result;
}

float2 evaluateSingleDominantMicroParallax(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame,
                                           float layerIndex, float2 phaseOffsetCoordinate) {
    if (dot(frame.majorParallaxStepCoordinate, frame.majorParallaxStepCoordinate) <= 1.0e-10) {
        return float2(0.0, 0.0);
    }
    const float2 baseCoordinate = frac(frame.majorPlane.primaryFineCoordinate + phaseOffsetCoordinate);
    const float heightOne = normalHeightCavityArray.SampleLevel(
        float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.28, layerIndex), frame.majorPlane.fineMipLevel).b;
    const float heightTwo = normalHeightCavityArray.SampleLevel(
        float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.62, layerIndex), frame.majorPlane.fineMipLevel).b;
    const float heightThree = normalHeightCavityArray.SampleLevel(
        float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.94, layerIndex), frame.majorPlane.fineMipLevel).b;
    float hitFraction = 0.94;
    if (heightOne >= 0.72) {
        hitFraction = 0.28 * saturate((1.0 - heightOne) / 0.28);
    } else if (heightTwo >= 0.38) {
        const float deltaOne = max(0.72 - heightOne, 1.0e-4);
        hitFraction = lerp(0.28, 0.62, deltaOne / (deltaOne + max(heightTwo - 0.38, 0.0)));
    } else if (heightThree >= 0.06) {
        const float deltaTwo = max(0.38 - heightTwo, 1.0e-4);
        hitFraction = lerp(0.62, 0.94, deltaTwo / (deltaTwo + max(heightThree - 0.06, 0.0)));
    }
    return frame.majorParallaxStepCoordinate * hitFraction;
}

float evaluateSingleDominantHeightMicroShadow(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame,
                                              float layerIndex, float2 phaseOffsetCoordinate,
                                              float2 parallaxOffsetCoordinate, float centerHeight) {
    if (frame.microShadowFade <= 1.0e-3) {
        return 1.0;
    }
    const float2 centerCoordinate =
        frac(frame.majorPlane.primaryFineCoordinate + phaseOffsetCoordinate + parallaxOffsetCoordinate);
    const float nearSampleHeight = normalHeightCavityArray.SampleLevel(
        float3(centerCoordinate + frame.majorSunRateCoordinate * 0.025, layerIndex), frame.majorPlane.fineMipLevel).b;
    const float farSampleHeight = normalHeightCavityArray.SampleLevel(
        float3(centerCoordinate + frame.majorSunRateCoordinate * 0.070, layerIndex), frame.majorPlane.fineMipLevel).b;
    const float nearOcclusion = saturate((nearSampleHeight - centerHeight - 0.025 * frame.sunHeightRisePerMeter) * 4.5);
    const float farOcclusion = saturate((farSampleHeight - centerHeight - 0.070 * frame.sunHeightRisePerMeter) * 3.2);
    return clamp(1.0 - max(nearOcclusion, farOcclusion * 0.85) * 0.82 * frame.microShadowFade, 0.18, 1.0);
}
