// Fullscreen Reverse-Z Horizon Panorama composite fragment shader: blends the amortized 50-250 km panoramic horizon
// strip cleanly behind live 0-50 km AdaptiveTerrain geometry and in front of PlanetSurfaceSky, with smooth 45-55 km
// handoff, zero black band, exact Reverse-Z SV_Depth export for downstream translucent ocean/plumes, and live exposure.
#include "horizon-panorama/HorizonPanoramaShared.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<HorizonPanoramaCompositeUniforms> compositeUniforms : register(b0, space3);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space3);
Sampler2D panoramaRadianceAndCoverageTexture : register(t0, space2) : register(s0, space2);
Sampler2D panoramaRadialDistanceTexture : register(t1, space2) : register(s1, space2);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<HorizonPanoramaCompositeUniforms> compositeUniforms;
[[vk::binding(1, 3)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(0, 2)]] Sampler2D panoramaRadianceAndCoverageTexture;
[[vk::binding(1, 2)]] Sampler2D panoramaRadialDistanceTexture;
[[vk::binding(2, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

struct HorizonPanoramaFullscreenInput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
};

struct HorizonPanoramaCompositeOutput {
    float4 color : SV_Target;
    float depth : SV_Depth;
};

uint loadCompositeVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

// Resolves nearest positive distance across the 2x2 bilinear neighborhood so anti-aliased mountain ridge edges never
// drop to 0.0 sky distance or suffer depth-edge fringing.
float sampleConservativePanoramaRadialDistanceMeters(float2 textureCoordinate, uint2 panoramaDimensions) {
    const float centerDistance = panoramaRadialDistanceTexture.SampleLevel(textureCoordinate, 0.0).r;
    if (centerDistance > 0.0) {
        return centerDistance;
    }
    const float2 texelStep = float2(1.0 / float(max(panoramaDimensions.x, 1u)),
                                    1.0 / float(max(panoramaDimensions.y, 1u)));
    const float belowDistance =
        panoramaRadialDistanceTexture.SampleLevel(textureCoordinate + float2(0.0, texelStep.y), 0.0).r;
    const float leftDistance =
        panoramaRadialDistanceTexture.SampleLevel(textureCoordinate - float2(texelStep.x, 0.0), 0.0).r;
    const float rightDistance =
        panoramaRadialDistanceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, 0.0), 0.0).r;
    float resolvedDistance = 0.0;
    if (belowDistance > 0.0) {
        resolvedDistance = belowDistance;
    }
    if (leftDistance > 0.0) {
        resolvedDistance = (resolvedDistance > 0.0) ? min(resolvedDistance, leftDistance) : leftDistance;
    }
    if (rightDistance > 0.0) {
        resolvedDistance = (resolvedDistance > 0.0) ? min(resolvedDistance, rightDistance) : rightDistance;
    }
    return resolvedDistance;
}

[shader("fragment")]
HorizonPanoramaCompositeOutput fragmentMain(HorizonPanoramaFullscreenInput input) {
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    if (pixelCoordinate.x >= input.targetDimensions.x || pixelCoordinate.y >= input.targetDimensions.y) {
        discard;
    }

    const float rayLength = max(length(input.eyeRelativeRay), 1.0e-5);
    const float3 rayDirectionUnit = input.eyeRelativeRay / rayLength;
    float2 panoramaCoordinate;
    if (!projectRayDirectionToHorizonPanoramaCoordinate(
            rayDirectionUnit, compositeUniforms.basisEastAndMinimumElevationRadians.xyz,
            compositeUniforms.basisUpAndMaximumElevationRadians.xyz,
            compositeUniforms.basisSouthAndInverseElevationSpan.xyz,
            compositeUniforms.basisEastAndMinimumElevationRadians.w,
            compositeUniforms.basisUpAndMaximumElevationRadians.w,
            compositeUniforms.basisSouthAndInverseElevationSpan.w, panoramaCoordinate)) {
        discard;
    }

    const float4 sampledRadianceAndCoverage =
        panoramaRadianceAndCoverageTexture.SampleLevel(panoramaCoordinate, 0.0);
    const float rawCoverage = saturate(sampledRadianceAndCoverage.a);
    if (rawCoverage <= 1.0e-4) {
        discard;
    }

    const float radialDistanceMeters = sampleConservativePanoramaRadialDistanceMeters(
        panoramaCoordinate, compositeUniforms.panoramaDimensionsAndReserved.xy);
    if (radialDistanceMeters <= 0.0) {
        discard;
    }

    const float blendStartMeters = compositeUniforms.blendRangeAndFadeMeters.x;
    const float blendEndMeters = compositeUniforms.blendRangeAndFadeMeters.y;
    const bool hasLiveVisibilityDepth = compositeUniforms.cameraLookAndFlags.w > 0.5;
    uint liveDepthBits = 0u;
    if (hasLiveVisibilityDepth) {
        const uint pixelLinearIndex = pixelCoordinate.y * input.targetDimensions.x + pixelCoordinate.x;
        liveDepthBits = loadCompositeVisibilityDepthBits(pixelLinearIndex);
    }

    float handoffAlpha = 1.0;
    float liveDeviceDepth = 0.0;
    if (liveDepthBits != 0u) {
        liveDeviceDepth = asfloat(liveDepthBits);
        const float liveLinearViewDepthMeters = convertVisibilityDepthToLinearMeters(
            liveDeviceDepth, input.nearAndFarPlanesMeters.x, input.nearAndFarPlanesMeters.y);
        const float liveRadialDistanceMeters = liveLinearViewDepthMeters * rayLength;
        if (liveRadialDistanceMeters < blendStartMeters) {
            discard;
        }
        // Prevent distant mountains behind any nearer live ridge from bleeding through foreground terrain.
        if ((liveRadialDistanceMeters + 1500.0) < radialDistanceMeters) {
            discard;
        }
        handoffAlpha = smoothstep(blendStartMeters, blendEndMeters, liveRadialDistanceMeters);
        if (handoffAlpha <= 1.0e-4) {
            discard;
        }
    }

    const float finalAlpha = saturate(rawCoverage * handoffAlpha);
    const float3 unpremultipliedSceneRadiance =
        max(sampledRadianceAndCoverage.rgb / max(rawCoverage, 1.0e-4), float3(0.0, 0.0, 0.0));
    const float panoramaLinearViewDepthMeters = radialDistanceMeters / rayLength;
    const float panoramaDeviceDepth = convertLinearViewDepthMetersToReversedZ(
        panoramaLinearViewDepthMeters, input.nearAndFarPlanesMeters.x, input.nearAndFarPlanesMeters.y);

    HorizonPanoramaCompositeOutput output;
    output.color = resolveSurfaceDisplayOutput(unpremultipliedSceneRadiance, finalAlpha,
                                               surfaceUniforms.cameraExposureScale,
                                               surfaceUniforms.linearHdrOutput > 0.5, input.clipPosition.xy);
    output.depth = (liveDepthBits != 0u) ? lerp(liveDeviceDepth, panoramaDeviceDepth, handoffAlpha)
                                         : panoramaDeviceDepth;
    return output;
}
