// Half-resolution (<= 640x360) blue-noise-jittered spherical-shell raymarcher for physically-based polar aurora
// curtains and night-sky mesopause airglow with rotational world-ray temporal reprojection and 3x3 threadgroup
// neighborhood clamping for zero-ghosting noise-free convergence.
#include "aurora-airglow/AuroraAirglowPhysics.slang"
#include "aurora-airglow/AuroraAirglowUniforms.slang"
#include "world/OctahedralNormalEncoding.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> previousAuroraLayerTexture : register(t0, space0) : register(s0, space0);
Sampler2D blueNoiseDitherTexture : register(t1, space0) : register(s1, space0);
WTexture2D<half4> currentAuroraLayerOutputTexture : register(u0, space1);
ConstantBuffer<AuroraAirglowPassUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<AuroraAirglowPassUniforms> uniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> previousAuroraLayerTexture;
[[vk::binding(1, 0)]] Sampler2D blueNoiseDitherTexture;
[[vk::binding(0, 1)]] WTexture2D<half4> currentAuroraLayerOutputTexture;
#endif

groupshared float3 sharedTileCurrentRadiance[8][8];

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint layerWidth = uniforms.dimensionsAndFrameIndex.x;
    const uint layerHeight = uniforms.dimensionsAndFrameIndex.y;
    const bool pixelInsideBounds = threadIdentifier.x < layerWidth && threadIdentifier.y < layerHeight;

    float3 currentRadiance = float3(0.0, 0.0, 0.0);
    float3 viewDirectionUnit = float3(0.0, 1.0, 0.0);
    if (pixelInsideBounds) {
        const float2 textureCoordinate = (float2(threadIdentifier.xy) + float2(0.5, 0.5)) /
                                         float2(max(float(layerWidth), 1.0), max(float(layerHeight), 1.0));
        const float normalizedDeviceX = 2.0 * textureCoordinate.x - 1.0;
        const float normalizedDeviceY = 1.0 - 2.0 * textureCoordinate.y;
        const float3 worldRay = uniforms.worldLookAndElapsedSeconds.xyz +
                                uniforms.worldRightAndScaleHeightMeters.xyz * normalizedDeviceX +
                                uniforms.worldUpAndEmissionScale.xyz * normalizedDeviceY;
        viewDirectionUnit = normalize(worldRay);

        // Roberts R2 quasi-random golden-ratio sequence shifting the 64x64 Void-and-Cluster blue-noise tile per frame.
        const float frameNumber = float(uniforms.dimensionsAndFrameIndex.w);
        const float2 blueNoiseCoordinate =
            (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * (1.0 / 64.0) +
            frac(frameNumber * float2(0.7548776662, 0.5698402910));
        const float jitterFraction = clamp(blueNoiseDitherTexture.SampleLevel(blueNoiseCoordinate, 0.0).r, 0.02, 0.98);

        currentRadiance = evaluateSurfaceAuroraAndAirglowAlongRay(
            uniforms.observerPositionAndPlanetRadiusMeters.xyz, viewDirectionUnit,
            uniforms.observerPositionAndPlanetRadiusMeters.w, uniforms.sunDirectionAndOccluderRadiusMeters.w,
            uniforms.worldRightAndScaleHeightMeters.w, uniforms.sunDirectionAndOccluderRadiusMeters.xyz,
            uniforms.worldLookAndElapsedSeconds.w, uniforms.worldUpAndEmissionScale.w, jitterFraction, 24);
    }

    sharedTileCurrentRadiance[groupThreadIdentifier.y][groupThreadIdentifier.x] = currentRadiance;
    GroupMemoryBarrierWithGroupSync();

    if (!pixelInsideBounds) {
        return;
    }

    float3 resolvedRadiance = currentRadiance;
    if (uniforms.previousWorldUpAndHistoryValid.w > 0.5) {
        // Rotational world-ray reprojection into the previous frame's camera frustum (aurora sits at 90-310 km
        // distance, so angular parallax across single-frame observer motion is sub-pixel).
        const float3 previousLook = uniforms.previousWorldLookAndCloudCoverage.xyz;
        const float3 previousRight = uniforms.previousWorldRightAndVerticalTransmittance.xyz;
        const float3 previousUp = uniforms.previousWorldUpAndHistoryValid.xyz;
        const float lookProjection = dot(viewDirectionUnit, previousLook);
        const float previousLookLengthSquared = max(dot(previousLook, previousLook), 1.0e-8);
        if (lookProjection > 1.0e-3) {
            const float3 projectedRay = viewDirectionUnit * (previousLookLengthSquared / lookProjection) - previousLook;
            const float previousNormalizedDeviceX =
                dot(projectedRay, previousRight) / max(dot(previousRight, previousRight), 1.0e-8);
            const float previousNormalizedDeviceY =
                dot(projectedRay, previousUp) / max(dot(previousUp, previousUp), 1.0e-8);
            const float2 previousTextureCoordinate =
                float2(0.5 * previousNormalizedDeviceX + 0.5, 0.5 - 0.5 * previousNormalizedDeviceY);
            if (previousTextureCoordinate.x >= 0.0 && previousTextureCoordinate.x <= 1.0 &&
                previousTextureCoordinate.y >= 0.0 && previousTextureCoordinate.y <= 1.0) {
                float3 neighborhoodMinimum = currentRadiance;
                float3 neighborhoodMaximum = currentRadiance;
                const int localX = int(groupThreadIdentifier.x);
                const int localY = int(groupThreadIdentifier.y);
                for (int offsetY = -1; offsetY <= 1; ++offsetY) {
                    const int neighborY = clamp(localY + offsetY, 0, 7);
                    for (int offsetX = -1; offsetX <= 1; ++offsetX) {
                        const int neighborX = clamp(localX + offsetX, 0, 7);
                        const float3 neighborRadiance = sharedTileCurrentRadiance[neighborY][neighborX];
                        neighborhoodMinimum = min(neighborhoodMinimum, neighborRadiance);
                        neighborhoodMaximum = max(neighborhoodMaximum, neighborRadiance);
                    }
                }
                const float3 rawHistoryRadiance =
                    float3(sanitizeHalfRadiance3(previousAuroraLayerTexture.SampleLevel(previousTextureCoordinate, 0.0).rgb));
                const float3 clampedHistoryRadiance =
                    clamp(rawHistoryRadiance, neighborhoodMinimum * 0.90, neighborhoodMaximum * 1.12 + float3(0.002));
                resolvedRadiance = lerp(clampedHistoryRadiance, currentRadiance, 0.28);
            }
        }
    }

    currentAuroraLayerOutputTexture.Store(threadIdentifier.xy,
                                          half4(clampLinearRadianceToSafeHalf3(resolvedRadiance), half(1.0h)));
}
