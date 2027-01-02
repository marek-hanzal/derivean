// Cohesive full-layer temporal resolve compute pass (359 lines) for the 2x2 Bayer dispersed-dot volumetric sky & cloud
// raymarcher: uses exact validity-weighted 4-tap fresh reconstruction (zero dark solid-planet bleed along mountain
// silhouettes), 2-step cloud-depth + wind-drift parallax motion vector reprojection, Salvi (2016) 3x3 valid-only
// variance clipping, and seamless fresh-vs-neighbor blending during camera motion and cloud evolution (eliminating
// 4x4 checkerboard breakup and flickering while converging monotonically in 4 frames on static cameras).
// References: Bayer (1973); Schneider (2017, 2023 Nubis); Salvi (2016) (docs/credits.md).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "volumetric-clouds/VolumetricCloudTemporalShared.slang"
#include "world/CloudMacroFieldCommon.slang"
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

bool isUnshadedSkySentinel(float4 inscatterSample) {
    return inscatterSample.a < -0.25;
}

bool isSolidPlanetOccludedTexel(float4 inscatterSample, float4 opticalDepthSample) {
    return !isUnshadedSkySentinel(inscatterSample) && inscatterSample.a <= 1.0e-4 && opticalDepthSample.x > 30.0;
}

bool projectWorldRayToPreviousSkyCoordinate(
    float3 observerPositionMeters, float3 viewDirectionUnit, float3 observerDisplacementMeters,
    float normalizedParallaxDistance, float deltaWindDriftAngleRadians, float3 previousLook, float3 previousRight,
    float3 previousUp, float2 layerDimensions, out float2 previousCoordinateOut
) {
    previousCoordinateOut = float2(0.0, 0.0);
    const bool hasCloudParallax = normalizedParallaxDistance < 0.995 && normalizedParallaxDistance > 1.0e-4;
    const float effectiveParallaxDistanceMeters =
        hasCloudParallax ? (normalizedParallaxDistance * volumetricCloudParallaxDistanceScaleMeters) : 0.0;
    float3 previousWorldRay = effectiveParallaxDistanceMeters > 1.0
        ? (observerDisplacementMeters + viewDirectionUnit * effectiveParallaxDistanceMeters)
        : viewDirectionUnit;
    // Cloud density at planet-centered position P is sampled at R_y(coriolis + omega * t) * P. Therefore the same
    // parcel at t_prev = t_curr - dt sat at P_prev = R_y(+deltaWindDriftAngleRadians) * P_curr, shifting the
    // previous-observer ray by the cancellation-free planet-centered rotation delta (R_y(+dtheta) - I) * P_curr.
    if (hasCloudParallax && abs(deltaWindDriftAngleRadians) > 1.0e-9) {
        const float3 currentCloudWorldMeters =
            observerPositionMeters + viewDirectionUnit * effectiveParallaxDistanceMeters;
        const float halfDrift = 0.5 * deltaWindDriftAngleRadians;
        const float sineHalfDrift = sin(halfDrift);
        const float oneMinusCosine = 2.0 * sineHalfDrift * sineHalfDrift;
        const float sineDrift = sin(deltaWindDriftAngleRadians);
        previousWorldRay += float3(
            -oneMinusCosine * currentCloudWorldMeters.x - sineDrift * currentCloudWorldMeters.z,
            0.0,
            sineDrift * currentCloudWorldMeters.x - oneMinusCosine * currentCloudWorldMeters.z
        );
    }

    const float previousLookLengthSquared = max(dot(previousLook, previousLook), 1.0e-8);
    const float forwardProjection = dot(previousWorldRay, previousLook) / previousLookLengthSquared;
    if (forwardProjection <= 1.0e-5) {
        return false;
    }
    const float3 projectedRay = previousWorldRay / forwardProjection;
    const float previousNormalizedDeviceX =
        dot(projectedRay - previousLook, previousRight) / max(dot(previousRight, previousRight), 1.0e-8);
    const float previousNormalizedDeviceY =
        dot(projectedRay - previousLook, previousUp) / max(dot(previousUp, previousUp), 1.0e-8);
    previousCoordinateOut = float2(0.5 * previousNormalizedDeviceX + 0.5, 0.5 - 0.5 * previousNormalizedDeviceY);
    const float2 halfTexelMargin = float2(0.5, 0.5) / max(layerDimensions, float2(1.0, 1.0));
    return previousCoordinateOut.x >= halfTexelMargin.x && previousCoordinateOut.x <= (1.0 - halfTexelMargin.x) &&
        previousCoordinateOut.y >= halfTexelMargin.y && previousCoordinateOut.y <= (1.0 - halfTexelMargin.y);
}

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
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, -1.0));
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, float4(32.0, 32.0, 32.0, 0.0));
        return;
    }

    const uint subgridWidthPixels = temporalUniforms.layerAndQuarterDimensions.z;
    const uint subgridHeightPixels = temporalUniforms.layerAndQuarterDimensions.w;
    const uint bayerOffsetX = temporalUniforms.bayerOffsetBootstrapAndFrameIndex.x;
    const uint bayerOffsetY = temporalUniforms.bayerOffsetBootstrapAndFrameIndex.y;
    const uint cellX = min(threadIdentifier.x / 2u, subgridWidthPixels - 1u);
    const uint cellY = min(threadIdentifier.y / 2u, subgridHeightPixels - 1u);
    const float2 inverseSubgridDimensions =
        float2(1.0, 1.0) / max(float2(float(subgridWidthPixels), float(subgridHeightPixels)), float2(1.0, 1.0));

    const bool isFreshBayerPixel =
        (min(cellX * 2u + bayerOffsetX, fullWidthPixels - 1u) == threadIdentifier.x) &&
        (min(cellY * 2u + bayerOffsetY, fullHeightPixels - 1u) == threadIdentifier.y);

    // Determine exact solid-planet occlusion for this full-layer ray so ground sentinels never pollute sky pixels.
    const float2 layerDimensions = float2(float(fullWidthPixels), float(fullHeightPixels));
    const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
    const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
    const float3 worldRay = reconstructSkyWorldRayFromPixelCenter(
        float2(float(threadIdentifier.x), float(threadIdentifier.y)), layerDimensions,
        uniforms.worldLookAndExposure.xyz, uniforms.worldRight.xyz, uniforms.worldUp.xyz
    );
    const float3 viewDirectionUnit = normalize(worldRay);
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float requestedOccluderRadiusMeters =
        uniforms.observerPositionMeters.w > 0.0 ? uniforms.observerPositionMeters.w : planetRadiusMeters;
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
    const bool currentRayOccludedBySolidPlanet = (rayFrame.observerProjectionMeters < 0.0) &&
        (rayFrame.impactDistanceSquared < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    const float limbCosine = clamp(effectiveOccluderRadiusMeters / max(rayFrame.observerRadiusMeters, 1.0), 0.0, 1.0);
    const float limbSine = sqrt(max(0.0, 1.0 - limbCosine * limbCosine));
    const float rayUpwardSine = rayFrame.observerProjectionMeters / max(rayFrame.observerRadiusMeters, 1.0);
    const bool currentRayDeeplyOccluded = currentRayOccludedBySolidPlanet && (rayUpwardSine < -(limbSine + 0.045));
    if (currentRayDeeplyOccluded) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, -1.0));
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, float4(32.0, 32.0, 32.0, 0.0));
        return;
    }

    // Evaluate validity-weighted fresh estimate aligned to the active 2x2 Bayer sub-lattice.
    float4 freshInscatter = float4(0.0, 0.0, 0.0, currentRayOccludedBySolidPlanet ? 0.0 : 1.0);
    float4 freshOpticalDepth = float4(32.0, 32.0, 32.0, 0.0);
    if (isFreshBayerPixel) {
        const float2 exactSubgridCoordinate =
            (float2(float(cellX), float(cellY)) + float2(0.5, 0.5)) * inverseSubgridDimensions;
        freshInscatter = float4(quarterInscatterTexture.SampleLevel(exactSubgridCoordinate, 0.0));
        freshOpticalDepth = float4(quarterOpticalDepthTexture.SampleLevel(exactSubgridCoordinate, 0.0));
    } else {
        const float2 continuousSubgrid =
            (float2(float(threadIdentifier.x), float(threadIdentifier.y)) -
             float2(float(bayerOffsetX), float(bayerOffsetY))) *
            0.5;
        const int2 baseSubgrid = int2(floor(continuousSubgrid));
        const float2 subgridFraction = saturate(continuousSubgrid - float2(baseSubgrid));
        const float weights[4] = {
            (1.0 - subgridFraction.x) * (1.0 - subgridFraction.y),
            subgridFraction.x * (1.0 - subgridFraction.y),
            (1.0 - subgridFraction.x) * subgridFraction.y,
            subgridFraction.x * subgridFraction.y,
        };
        const int2 offsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};
        float4 inscatterAccumulated = float4(0.0, 0.0, 0.0, 0.0);
        float4 opticalDepthAccumulated = float4(0.0, 0.0, 0.0, 0.0);
        float validWeightSum = 0.0;
        float4 shadedFallbackInscatter = float4(0.0, 0.0, 0.0, 0.0);
        float4 shadedFallbackOpticalDepth = float4(0.0, 0.0, 0.0, 0.0);
        float shadedFallbackWeightSum = 0.0;
        [unroll]
        for (int tapIndex = 0; tapIndex < 4; ++tapIndex) {
            const int tapX = clamp(baseSubgrid.x + offsets[tapIndex].x, 0, int(subgridWidthPixels) - 1);
            const int tapY = clamp(baseSubgrid.y + offsets[tapIndex].y, 0, int(subgridHeightPixels) - 1);
            const float2 tapCoordinate = (float2(float(tapX), float(tapY)) + float2(0.5, 0.5)) * inverseSubgridDimensions;
            const float4 tapInscatter = float4(quarterInscatterTexture.SampleLevel(tapCoordinate, 0.0));
            const float4 tapOpticalDepth = float4(quarterOpticalDepthTexture.SampleLevel(tapCoordinate, 0.0));
            if (isUnshadedSkySentinel(tapInscatter)) {
                continue;
            }
            const float tapWeight = weights[tapIndex];
            shadedFallbackInscatter += tapInscatter * tapWeight;
            shadedFallbackOpticalDepth += tapOpticalDepth * tapWeight;
            shadedFallbackWeightSum += tapWeight;
            const bool tapSolidOccluded = isSolidPlanetOccludedTexel(tapInscatter, tapOpticalDepth);
            if (tapSolidOccluded == currentRayOccludedBySolidPlanet) {
                inscatterAccumulated += tapInscatter * tapWeight;
                opticalDepthAccumulated += tapOpticalDepth * tapWeight;
                validWeightSum += tapWeight;
            }
        }
        if (validWeightSum > 1.0e-4) {
            freshInscatter = inscatterAccumulated / validWeightSum;
            freshOpticalDepth = opticalDepthAccumulated / validWeightSum;
        } else if (shadedFallbackWeightSum > 1.0e-4) {
            freshInscatter = shadedFallbackInscatter / shadedFallbackWeightSum;
            freshOpticalDepth = shadedFallbackOpticalDepth / shadedFallbackWeightSum;
        }
    }

    const bool historyValid = temporalUniforms.scissorHistoryAndBlendParameters.y > 0.5;
    if (!historyValid) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshOpticalDepth);
        return;
    }

    // Compute 3x3 valid-only Salvi (2016) first/second moments over the 2x2 sub-lattice (strictly excluding
    // solid-planet sentinels so mountain/horizon silhouettes never drag cloud bounds down toward black!).
    float3 meanInscatter = float3(0.0, 0.0, 0.0);
    float3 meanInscatterSquared = float3(0.0, 0.0, 0.0);
    float3 meanOpticalDepth = float3(0.0, 0.0, 0.0);
    float3 meanOpticalDepthSquared = float3(0.0, 0.0, 0.0);
    float3 minimumValidInscatter = float3(1.0e20, 1.0e20, 1.0e20);
    float3 maximumValidInscatter = float3(0.0, 0.0, 0.0);
    float3 minimumValidOpticalDepth = float3(32.0, 32.0, 32.0);
    float3 maximumValidOpticalDepth = float3(0.0, 0.0, 0.0);
    float validNeighborCount = 0.0;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int sampleX = clamp(int(cellX) + offsetX, 0, int(subgridWidthPixels) - 1);
            const int sampleY = clamp(int(cellY) + offsetY, 0, int(subgridHeightPixels) - 1);
            const float2 sampleCoordinate = (float2(float(sampleX), float(sampleY)) + float2(0.5, 0.5)) * inverseSubgridDimensions;
            const float4 neighborInscatter = float4(quarterInscatterTexture.SampleLevel(sampleCoordinate, 0.0));
            const float4 neighborOpticalDepth = float4(quarterOpticalDepthTexture.SampleLevel(sampleCoordinate, 0.0));
            if (isUnshadedSkySentinel(neighborInscatter)) {
                continue;
            }
            const bool neighborSolidOccluded = isSolidPlanetOccludedTexel(neighborInscatter, neighborOpticalDepth);
            if (neighborSolidOccluded != currentRayOccludedBySolidPlanet) {
                continue;
            }
            meanInscatter += neighborInscatter.rgb;
            meanInscatterSquared += neighborInscatter.rgb * neighborInscatter.rgb;
            meanOpticalDepth += neighborOpticalDepth.rgb;
            meanOpticalDepthSquared += neighborOpticalDepth.rgb * neighborOpticalDepth.rgb;
            minimumValidInscatter = min(minimumValidInscatter, neighborInscatter.rgb);
            maximumValidInscatter = max(maximumValidInscatter, neighborInscatter.rgb);
            minimumValidOpticalDepth = min(minimumValidOpticalDepth, neighborOpticalDepth.rgb);
            maximumValidOpticalDepth = max(maximumValidOpticalDepth, neighborOpticalDepth.rgb);
            validNeighborCount += 1.0;
        }
    }

    // 2-step cloud-depth + wind-drift parallax reprojection: initial lookup with fresh local cloud depth, refined
    // once using history's own exact per-pixel cloud depth so foreground clouds and clear sky never mix motion vectors.
    const float3 previousObserverPositionMeters = temporalUniforms.previousObserverPositionMetersAndReserved.xyz;
    const float3 observerDisplacementMeters = observerPositionMeters - previousObserverPositionMeters;
    const float3 previousLook = temporalUniforms.previousWorldLookAndReserved.xyz;
    const float3 previousRight = temporalUniforms.previousWorldRightAndReserved.xyz;
    const float3 previousUp = temporalUniforms.previousWorldUpAndReserved.xyz;
    const float deltaWindDriftAngleRadians = temporalUniforms.previousWorldRightAndReserved.w;

    float2 previousCoordinate = float2(0.0, 0.0);
    if (!projectWorldRayToPreviousSkyCoordinate(
            observerPositionMeters, viewDirectionUnit, observerDisplacementMeters, freshInscatter.a,
            deltaWindDriftAngleRadians, previousLook, previousRight, previousUp, layerDimensions,
            previousCoordinate)) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshOpticalDepth);
        return;
    }

    float4 historyInscatter = float4(previousInscatterHistoryTexture.SampleLevel(previousCoordinate, 0.0));
    float4 historyOpticalDepth = float4(previousOpticalDepthHistoryTexture.SampleLevel(previousCoordinate, 0.0));

    if (!currentRayOccludedBySolidPlanet && !isUnshadedSkySentinel(historyInscatter) &&
        !isSolidPlanetOccludedTexel(historyInscatter, historyOpticalDepth) &&
        abs(historyInscatter.a - freshInscatter.a) > 0.01) {
        float2 refinedPreviousCoordinate = previousCoordinate;
        if (projectWorldRayToPreviousSkyCoordinate(
                observerPositionMeters, viewDirectionUnit, observerDisplacementMeters, historyInscatter.a,
                deltaWindDriftAngleRadians, previousLook, previousRight, previousUp, layerDimensions,
                refinedPreviousCoordinate)) {
            const float4 refinedInscatter =
                float4(previousInscatterHistoryTexture.SampleLevel(refinedPreviousCoordinate, 0.0));
            const float4 refinedOpticalDepth =
                float4(previousOpticalDepthHistoryTexture.SampleLevel(refinedPreviousCoordinate, 0.0));
            if (!isUnshadedSkySentinel(refinedInscatter) &&
                !isSolidPlanetOccludedTexel(refinedInscatter, refinedOpticalDepth)) {
                previousCoordinate = refinedPreviousCoordinate;
                historyInscatter = refinedInscatter;
                historyOpticalDepth = refinedOpticalDepth;
            }
        }
    }

    const bool historySolidOccluded = isSolidPlanetOccludedTexel(historyInscatter, historyOpticalDepth);
    if (isUnshadedSkySentinel(historyInscatter) || historySolidOccluded != currentRayOccludedBySolidPlanet) {
        resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshInscatter);
        resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshOpticalDepth);
        return;
    }

    const float2 pixelMotionPixels =
        abs((previousCoordinate * layerDimensions) - (float2(float(threadIdentifier.x), float(threadIdentifier.y)) + float2(0.5, 0.5)));
    const float motionDistancePixels = max(pixelMotionPixels.x, pixelMotionPixels.y);
    const float staticPreserveGate = saturate(temporalUniforms.scissorHistoryAndBlendParameters.w);

    // On a truly stationary camera with frozen wind/advection/optics, write the active 1/4 Bayer subpixel directly and
    // preserve the remaining 3/4 converged pixels bit-exact for deterministic 4-frame full-resolution convergence.
    if (motionDistancePixels < 0.01 && staticPreserveGate > 0.99) {
        if (isFreshBayerPixel) {
            resolvedInscatterOutputTexture.Store(threadIdentifier.xy, freshInscatter);
            resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, freshOpticalDepth);
        } else {
            resolvedInscatterOutputTexture.Store(threadIdentifier.xy, historyInscatter);
            resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, historyOpticalDepth);
        }
        return;
    }

    // Salvi (2016) variance-guided neighborhood clamping over valid same-class neighbors.
    const float staticConfidence = 1.0 - smoothstep(0.05, 1.5, motionDistancePixels);
    float3 clampedHistoryInscatter = historyInscatter.rgb;
    float3 clampedHistoryOpticalDepth = historyOpticalDepth.rgb;
    if (validNeighborCount >= 1.0) {
        const float inverseCount = 1.0 / validNeighborCount;
        const float3 averageInscatter = meanInscatter * inverseCount;
        const float3 standardDeviationInscatter =
            sqrt(max(meanInscatterSquared * inverseCount - averageInscatter * averageInscatter, float3(0.0, 0.0, 0.0)));
        const float3 averageOpticalDepth = meanOpticalDepth * inverseCount;
        const float3 standardDeviationOpticalDepth =
            sqrt(max(meanOpticalDepthSquared * inverseCount - averageOpticalDepth * averageOpticalDepth,
                     float3(0.0, 0.0, 0.0)));

        const float varianceGamma = lerp(1.35, 2.35, staticConfidence);
        const float3 inscatterPad = max(standardDeviationInscatter * varianceGamma, float3(0.012, 0.012, 0.012));
        const float3 opticalDepthPad = max(standardDeviationOpticalDepth * varianceGamma, float3(0.04, 0.04, 0.04));
        const float3 minimumClampInscatter = max(float3(0.0, 0.0, 0.0), min(minimumValidInscatter, averageInscatter - inscatterPad));
        const float3 maximumClampInscatter = max(maximumValidInscatter, averageInscatter + inscatterPad);
        const float3 minimumClampOpticalDepth =
            max(float3(0.0, 0.0, 0.0), min(minimumValidOpticalDepth, averageOpticalDepth - opticalDepthPad));
        const float3 maximumClampOpticalDepth =
            min(float3(32.0, 32.0, 32.0), max(maximumValidOpticalDepth, averageOpticalDepth + opticalDepthPad));

        const float3 varianceClampedInscatter = clamp(historyInscatter.rgb, minimumClampInscatter, maximumClampInscatter);
        const float3 varianceClampedOpticalDepth =
            clamp(historyOpticalDepth.rgb, minimumClampOpticalDepth, maximumClampOpticalDepth);
        const float staticPreserveWeight = staticConfidence * 0.96 * staticPreserveGate;
        clampedHistoryInscatter = lerp(varianceClampedInscatter, historyInscatter.rgb, staticPreserveWeight);
        clampedHistoryOpticalDepth = lerp(varianceClampedOpticalDepth, historyOpticalDepth.rgb, staticPreserveWeight);
    }

    const float baseHistoryWeight = saturate(temporalUniforms.scissorHistoryAndBlendParameters.z);
    // During camera motion or live cloud evolution, gently blend even the active 1/4 fresh Bayer pixel with validated
    // history (0.28) so adjacent pixels in each 2x2 block share identical temporal convergence with zero checkerboard seam.
    const float effectiveHistoryWeight = isFreshBayerPixel
        ? lerp(0.28, 0.0, staticConfidence * staticPreserveGate)
        : lerp(baseHistoryWeight * 0.88, lerp(baseHistoryWeight, 0.996, staticPreserveGate), staticConfidence);

    const float3 resolvedInscatterRgb = lerp(freshInscatter.rgb, clampedHistoryInscatter, effectiveHistoryWeight);
    const float3 resolvedOpticalDepthRgb = lerp(freshOpticalDepth.rgb, clampedHistoryOpticalDepth, effectiveHistoryWeight);
    const float resolvedParallaxDistance = lerp(freshInscatter.a, historyInscatter.a, effectiveHistoryWeight);
    const float resolvedCloudPresence = lerp(freshOpticalDepth.a, historyOpticalDepth.a, effectiveHistoryWeight);

    resolvedInscatterOutputTexture.Store(threadIdentifier.xy, float4(resolvedInscatterRgb, resolvedParallaxDistance));
    resolvedOpticalDepthOutputTexture.Store(threadIdentifier.xy, float4(resolvedOpticalDepthRgb, resolvedCloudPresence));
}
