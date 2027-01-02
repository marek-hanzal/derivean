// Full-layer temporal resolve pass for the 4x4 Bayer quarter-resolution volumetric sky & cloud raymarcher:
// writes the active 1/16 Bayer sub-pixel directly, parallax-reprojects the remaining 15/16 pixels from the previous
// frame using stored cloud hit distance, rejects horizon/border/depth disocclusions, clamps history against the
// fresh 3x3 quarter-resolution AABB (eliminating ghosting while converging monotonically to full crisp resolution).
// References: Bayer (1973); Schneider (2017, 2023 Nubis) (docs/credits.md).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "volumetric-clouds/VolumetricCloudTemporalShared.slang"
#include "world/PlanetaryRayGeometry.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> quarterInscatterTexture : register(t0, space0) : register(s0, space0);
Sampler2D<half4> quarterOpticalDepthTexture : register(t1, space0) : register(s1, space0);
Sampler2D<half4> previousInscatterHistoryTexture : register(t2, space0) : register(s2, space0);
Sampler2D<half4> previousOpticalDepthHistoryTexture : register(t3, space0) : register(s3, space0);
WTexture2D<float4> resolvedInscatterOutputTexture : register(u0, space1);
WTexture2D<float4> resolvedOpticalDepthOutputTexture : register(u1, space1);
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space2);
ConstantBuffer<VolumetricCloudTemporalUniforms> temporalUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
[[vk::binding(1, 2)]] ConstantBuffer<VolumetricCloudTemporalUniforms> temporalUniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> quarterInscatterTexture;
[[vk::binding(1, 0)]] Sampler2D<half4> quarterOpticalDepthTexture;
[[vk::binding(2, 0)]] Sampler2D<half4> previousInscatterHistoryTexture;
[[vk::binding(3, 0)]] Sampler2D<half4> previousOpticalDepthHistoryTexture;
[[vk::binding(0, 1)]] WTexture2D<float4> resolvedInscatterOutputTexture;
[[vk::binding(1, 1)]] WTexture2D<float4> resolvedOpticalDepthOutputTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint fullWidthPixels = temporalUniforms.layerAndQuarterDimensions.x;
    const uint fullHeightPixels = temporalUniforms.layerAndQuarterDimensions.y;
    if (threadIdentifier.x >= fullWidthPixels || threadIdentifier.y >= fullHeightPixels) {
        return;
    }

    const float horizonScissorHeightPixels = temporalUniforms.scissorHistoryAndBlendParameters.x;
    if (horizonScissorHeightPixels > 0.5 && float(threadIdentifier.y) >= horizonScissorHeightPixels) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, 0.0));
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, float4(32.0, 32.0, 32.0, 0.0));
        return;
    }

    const uint quarterWidthPixels = temporalUniforms.layerAndQuarterDimensions.z;
    const uint quarterHeightPixels = temporalUniforms.layerAndQuarterDimensions.w;
    const uint bayerOffsetX = temporalUniforms.bayerOffsetBootstrapAndFrameIndex.x;
    const uint bayerOffsetY = temporalUniforms.bayerOffsetBootstrapAndFrameIndex.y;
    const uint cellX = min(threadIdentifier.x / 4u, quarterWidthPixels - 1u);
    const uint cellY = min(threadIdentifier.y / 4u, quarterHeightPixels - 1u);

    const bool isFreshBayerPixel =
        (min(cellX * 4u + bayerOffsetX, fullWidthPixels - 1u) == threadIdentifier.x) &&
        (min(cellY * 4u + bayerOffsetY, fullHeightPixels - 1u) == threadIdentifier.y);
    if (isFreshBayerPixel) {
        const float2 exactQuarterCoordinate =
            (float2(float(cellX), float(cellY)) + float2(0.5, 0.5)) /
            max(float2(float(quarterWidthPixels), float(quarterHeightPixels)), float2(1.0, 1.0));
        resolvedInscatterOutputTexture.Store(
            threadIdentifier.xy, float4(quarterInscatterTexture.SampleLevel(exactQuarterCoordinate, 0.0))
        );
        resolvedOpticalDepthOutputTexture.Store(
            threadIdentifier.xy, float4(quarterOpticalDepthTexture.SampleLevel(exactQuarterCoordinate, 0.0))
        );
        return;
    }

    // Evaluate fresh bilinear spatial estimate aligned to the active Bayer sample lattice + 3x3 AABB bounds.
    const float2 inverseQuarterDimensions =
        float2(1.0, 1.0) / max(float2(float(quarterWidthPixels), float(quarterHeightPixels)), float2(1.0, 1.0));
    const float2 alignedQuarterCoordinate = saturate(
        ((float2(float(threadIdentifier.x), float(threadIdentifier.y)) - float2(float(bayerOffsetX), float(bayerOffsetY))) *
             0.25 +
         float2(0.5, 0.5)) *
        inverseQuarterDimensions
    );
    const float4 freshBilinearInscatter = float4(quarterInscatterTexture.SampleLevel(alignedQuarterCoordinate, 0.0));
    const float4 freshBilinearOpticalDepth =
        float4(quarterOpticalDepthTexture.SampleLevel(alignedQuarterCoordinate, 0.0));

    float3 minimumInscatter = float3(1.0e20, 1.0e20, 1.0e20);
    float3 maximumInscatter = float3(0.0, 0.0, 0.0);
    float3 minimumOpticalDepth = float3(32.0, 32.0, 32.0);
    float3 maximumOpticalDepth = float3(0.0, 0.0, 0.0);
    float minimumParallaxDistance = 1.0;
    bool neighborhoodHasSolidOcclusion = false;
    bool neighborhoodHasSky = false;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int sampleX = clamp(int(cellX) + offsetX, 0, int(quarterWidthPixels) - 1);
            const int sampleY = clamp(int(cellY) + offsetY, 0, int(quarterHeightPixels) - 1);
            const float2 sampleCoordinate = (float2(float(sampleX), float(sampleY)) + float2(0.5, 0.5)) * inverseQuarterDimensions;
            const float4 neighborInscatter = float4(quarterInscatterTexture.SampleLevel(sampleCoordinate, 0.0));
            const float4 neighborOpticalDepth = float4(quarterOpticalDepthTexture.SampleLevel(sampleCoordinate, 0.0));
            minimumInscatter = min(minimumInscatter, neighborInscatter.rgb);
            maximumInscatter = max(maximumInscatter, neighborInscatter.rgb);
            minimumOpticalDepth = min(minimumOpticalDepth, neighborOpticalDepth.rgb);
            maximumOpticalDepth = max(maximumOpticalDepth, neighborOpticalDepth.rgb);
            if (neighborInscatter.a > 1.0e-4) {
                minimumParallaxDistance = min(minimumParallaxDistance, neighborInscatter.a);
                neighborhoodHasSky = true;
            } else {
                neighborhoodHasSolidOcclusion = true;
            }
        }
    }

    const bool historyValid = temporalUniforms.scissorHistoryAndBlendParameters.y > 0.5;
    if (!historyValid) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshBilinearInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshBilinearOpticalDepth);
        return;
    }

    const float2 layerDimensions = float2(float(fullWidthPixels), float(fullHeightPixels));
    const float3 worldRay = reconstructSkyWorldRayFromPixelCenter(
        float2(float(threadIdentifier.x), float(threadIdentifier.y)), layerDimensions,
        uniforms.worldLookAndExposure.xyz, uniforms.worldRight.xyz, uniforms.worldUp.xyz
    );
    const float3 viewDirectionUnit = normalize(worldRay);
    const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
    const float3 previousObserverPositionMeters = temporalUniforms.previousObserverPositionMetersAndReserved.xyz;
    const float3 observerDisplacementMeters = observerPositionMeters - previousObserverPositionMeters;

    const float effectiveParallaxDistanceMeters = (minimumParallaxDistance < 0.995 && minimumParallaxDistance > 1.0e-4)
        ? (minimumParallaxDistance * volumetricCloudParallaxDistanceScaleMeters)
        : 0.0;
    const float3 previousWorldRay = effectiveParallaxDistanceMeters > 1.0
        ? (observerDisplacementMeters + viewDirectionUnit * effectiveParallaxDistanceMeters)
        : viewDirectionUnit;

    const float3 previousLook = temporalUniforms.previousWorldLookAndReserved.xyz;
    const float3 previousRight = temporalUniforms.previousWorldRightAndReserved.xyz;
    const float3 previousUp = temporalUniforms.previousWorldUpAndReserved.xyz;
    const float previousLookLengthSquared = max(dot(previousLook, previousLook), 1.0e-8);
    const float forwardProjection = dot(previousWorldRay, previousLook) / previousLookLengthSquared;
    if (forwardProjection <= 1.0e-5) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshBilinearInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshBilinearOpticalDepth);
        return;
    }

    const float3 projectedRay = previousWorldRay / forwardProjection;
    const float previousNormalizedDeviceX =
        dot(projectedRay - previousLook, previousRight) / max(dot(previousRight, previousRight), 1.0e-8);
    const float previousNormalizedDeviceY =
        dot(projectedRay - previousLook, previousUp) / max(dot(previousUp, previousUp), 1.0e-8);
    const float2 previousCoordinate =
        float2(0.5 * previousNormalizedDeviceX + 0.5, 0.5 - 0.5 * previousNormalizedDeviceY);
    const float2 halfTexelMargin = float2(0.5, 0.5) / max(layerDimensions, float2(1.0, 1.0));
    if (previousCoordinate.x < halfTexelMargin.x || previousCoordinate.x > 1.0 - halfTexelMargin.x ||
        previousCoordinate.y < halfTexelMargin.y || previousCoordinate.y > 1.0 - halfTexelMargin.y) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshBilinearInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshBilinearOpticalDepth);
        return;
    }

    const float4 historyInscatter = float4(previousInscatterHistoryTexture.SampleLevel(previousCoordinate, 0.0));
    const float4 historyOpticalDepth = float4(previousOpticalDepthHistoryTexture.SampleLevel(previousCoordinate, 0.0));

    // Reject solid-planet horizon disocclusion so opaque ground optical depth (32.0) never smears into sky pixels.
    const bool historySolidOccluded = historyInscatter.a <= 1.0e-4 && historyOpticalDepth.x > 30.0;
    const bool freshSolidOccluded = freshBilinearInscatter.a <= 1.0e-4 && freshBilinearOpticalDepth.x > 30.0;
    if ((historySolidOccluded != freshSolidOccluded) && neighborhoodHasSolidOcclusion && neighborhoodHasSky) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshBilinearInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshBilinearOpticalDepth);
        return;
    }

    const float2 pixelMotionPixels =
        abs((previousCoordinate * layerDimensions) - (float2(float(threadIdentifier.x), float(threadIdentifier.y)) + float2(0.5, 0.5)));
    const float motionDistancePixels = max(pixelMotionPixels.x, pixelMotionPixels.y);
    const float staticPreserveGate = saturate(temporalUniforms.scissorHistoryAndBlendParameters.w);
    // On a stationary camera with unchanged lighting/optics and zero dynamic cloud perturbation, keep converged
    // full-resolution non-Bayer pixels bit-exact while the active 1/16 Bayer subpixel refreshes at exact pixel center.
    if (motionDistancePixels < 0.01 && staticPreserveGate > 0.99) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, historyInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, historyOpticalDepth);
        return;
    }
    const float staticConfidence = 1.0 - smoothstep(0.05, 1.25, motionDistancePixels);
    // On moving cameras, strictly clamp history against the fresh 3x3 quarter-res neighborhood AABB to prevent ghost
    // trails; on stationary / micro-panning cameras (motion < 0.05 px), preserve crisp full-resolution sub-block cloud
    // florets from prior converged frames without crushing 1-2 px cloud edges to the 4x4 quarter-res grid.
    const float3 inscatterRange = max(maximumInscatter - minimumInscatter, float3(0.015, 0.015, 0.015));
    const float3 opticalDepthRange = max(maximumOpticalDepth - minimumOpticalDepth, float3(0.05, 0.05, 0.05));
    const float neighborhoodBoundsPaddingScale = lerp(0.04, 0.25, staticConfidence);
    const float3 boundsClampedInscatter = clamp(
        historyInscatter.rgb,
        max(float3(0.0, 0.0, 0.0), minimumInscatter - inscatterRange * neighborhoodBoundsPaddingScale),
        maximumInscatter + inscatterRange * neighborhoodBoundsPaddingScale
    );
    const float3 boundsClampedOpticalDepth = clamp(
        historyOpticalDepth.rgb,
        max(float3(0.0, 0.0, 0.0), minimumOpticalDepth - opticalDepthRange * neighborhoodBoundsPaddingScale),
        min(float3(32.0, 32.0, 32.0), maximumOpticalDepth + opticalDepthRange * neighborhoodBoundsPaddingScale)
    );
    const float staticPreserveWeight = staticConfidence * 0.96 * staticPreserveGate;
    const float3 clampedHistoryInscatter = lerp(boundsClampedInscatter, historyInscatter.rgb, staticPreserveWeight);
    const float3 clampedHistoryOpticalDepth = lerp(boundsClampedOpticalDepth, historyOpticalDepth.rgb, staticPreserveWeight);

    const float baseHistoryWeight = saturate(temporalUniforms.scissorHistoryAndBlendParameters.z);
    const float effectiveHistoryWeight =
        lerp(baseHistoryWeight * 0.88, lerp(baseHistoryWeight, 0.996, staticPreserveGate), staticConfidence);
    const float3 resolvedInscatterRgb = lerp(freshBilinearInscatter.rgb, clampedHistoryInscatter, effectiveHistoryWeight);
    const float3 resolvedOpticalDepthRgb =
        lerp(freshBilinearOpticalDepth.rgb, clampedHistoryOpticalDepth, effectiveHistoryWeight);
    const float resolvedParallaxDistance = lerp(freshBilinearInscatter.a, historyInscatter.a, effectiveHistoryWeight);
    const float resolvedCloudPresence = lerp(freshBilinearOpticalDepth.a, historyOpticalDepth.a, effectiveHistoryWeight);

    resolvedInscatterOutputTexture.Store(threadIdentifier.xy, float4(resolvedInscatterRgb, resolvedParallaxDistance));
    resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, float4(resolvedOpticalDepthRgb, resolvedCloudPresence));
}
