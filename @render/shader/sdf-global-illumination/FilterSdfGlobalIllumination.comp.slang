// Pass 2 of Band A 1-Bounce 3D SDF Global Illumination: shared-memory 13-tap depth+normal edge-preserving
// cross-bilateral spatial filter combined with #620 opaque motion-vector reprojection, opaque-only previous guide
// depth/normal disocclusion confidence (immune to post-translucent water depth), and soft neighborhood clamping.
#include "sdf-global-illumination/SdfGlobalIlluminationCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D rawRadianceAndSkyTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousHistoryRadianceTexture : register(t1, space0) : register(s1, space0);
Sampler2D temporalMotionVectorTexture : register(t2, space0) : register(s2, space0);
Texture2D<uint> currentGuideNormalAndDepthTexture : register(t3, space0);
Texture2D<uint> previousGuideNormalAndDepthTexture : register(t4, space0);
WTexture2D<float4> resolvedHistoryOutputTexture : register(u0, space1);
ConstantBuffer<SdfGlobalIlluminationUniforms> globalIlluminationUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
#else
// SDL Metal compute ABI binds uniforms first; sampled textures before read-only and read-write storage textures.
ConstantBuffer<SdfGlobalIlluminationUniforms> globalIlluminationUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
Sampler2D rawRadianceAndSkyTexture;
Sampler2D previousHistoryRadianceTexture;
Sampler2D temporalMotionVectorTexture;
Texture2D<uint> currentGuideNormalAndDepthTexture;
Texture2D<uint> previousGuideNormalAndDepthTexture;
WTexture2D<float4> resolvedHistoryOutputTexture;
#endif

groupshared float4 sharedRawRadianceAndSky[12][12];
groupshared float4 sharedGuideNormalAndDepth[12][12];

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const int2 groupOrigin = int2(groupIdentifier.xy * 8u);
    const int2 minimumViewportHalf = int2(globalIlluminationUniforms.activeHalfViewportBounds.xy);
    const int2 maximumViewportHalf = int2(globalIlluminationUniforms.activeHalfViewportBounds.zw);
    const float2 inverseHalfSize = globalIlluminationUniforms.inverseHalfSizeAndParameters.xy;
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    for (uint sampleIndex = localLinearIndex; sampleIndex < 144u; sampleIndex += 64u) {
        const uint tileRow = sampleIndex / 12u;
        const uint tileColumn = sampleIndex - tileRow * 12u;
        const int2 clampedPixel = clamp(groupOrigin + int2(int(tileColumn) - 2, int(tileRow) - 2),
                                        minimumViewportHalf, maximumViewportHalf);
        const float2 sampleTextureCoordinate = (float2(clampedPixel) + float2(0.5, 0.5)) * inverseHalfSize;
        sharedRawRadianceAndSky[tileRow][tileColumn] =
            rawRadianceAndSkyTexture.SampleLevel(sampleTextureCoordinate, 0.0);
        const uint packedGuide = currentGuideNormalAndDepthTexture.Load(int3(clampedPixel, 0));
        float3 unpackedNormalUnit;
        float unpackedLinearDepthMeters;
        unpackSdfGuideNormalAndDepthUint(packedGuide, unpackedNormalUnit, unpackedLinearDepthMeters);
        sharedGuideNormalAndDepth[tileRow][tileColumn] = float4(unpackedNormalUnit, unpackedLinearDepthMeters);
    }

    GroupMemoryBarrierWithGroupSync();

    const uint halfWidth = globalIlluminationUniforms.halfDimensionsAndFlags.x;
    const uint halfHeight = globalIlluminationUniforms.halfDimensionsAndFlags.y;
    if (threadIdentifier.x >= halfWidth || threadIdentifier.y >= halfHeight) {
        return;
    }

    const int2 halfCoordinate = int2(threadIdentifier.xy);
    if (halfCoordinate.x < minimumViewportHalf.x || halfCoordinate.y < minimumViewportHalf.y ||
        halfCoordinate.x > maximumViewportHalf.x || halfCoordinate.y > maximumViewportHalf.y) {
        resolvedHistoryOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const uint centerRow = groupThreadIdentifier.y + 2u;
    const uint centerColumn = groupThreadIdentifier.x + 2u;
    const float4 centerRawSample = sharedRawRadianceAndSky[centerRow][centerColumn];
    const float4 centerGuide = sharedGuideNormalAndDepth[centerRow][centerColumn];
    const float3 centerNormalUnit = centerGuide.xyz;
    const float centerDepthMeters = centerGuide.w;

    if (centerDepthMeters <= 1.0e-4) {
        resolvedHistoryOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    // 13-tap isotropic Gaussian cross-bilateral filter (r^2 <= 4: full 3x3 core + +-2 axial wings) with pre-unpacked
    // shared guide normals & depths (eliminates 91% of octahedral unpack ALU vs naive 5x5 unpack).
    static const int2 filterOffsets[13] = {
        int2(0, 0),  int2(-1, 0), int2(1, 0),  int2(0, -1), int2(0, 1),  int2(-1, -1), int2(1, -1),
        int2(-1, 1), int2(1, 1),  int2(-2, 0), int2(2, 0),  int2(0, -2), int2(0, 2),
    };
    static const float filterWeights[13] = {
        1.0000000, 0.7600672, 0.7600672, 0.7600672, 0.7600672, 0.5777022, 0.5777022,
        0.5777022, 0.5777022, 0.3337398, 0.3337398, 0.3337398, 0.3337398,
    };

    const float inverseDepthSigma = 1.0 / max(0.06 * centerDepthMeters, 0.20);
    float4 weightedRadianceAndSkySum = centerRawSample;
    float totalWeight = 1.0;
    float4 neighborhoodMinimum = centerRawSample;
    float4 neighborhoodMaximum = centerRawSample;

    [unroll]
    for (uint tapIndex = 1u; tapIndex < 13u; ++tapIndex) {
        const int2 offset = filterOffsets[tapIndex];
        const uint tileRow = uint(int(centerRow) + offset.y);
        const uint tileColumn = uint(int(centerColumn) + offset.x);
        const float4 neighborGuide = sharedGuideNormalAndDepth[tileRow][tileColumn];
        if (neighborGuide.w <= 1.0e-4) {
            continue;
        }
        const float depthDelta = abs(neighborGuide.w - centerDepthMeters) * inverseDepthSigma;
        const float depthWeight = exp2(-depthDelta * depthDelta * 5.77078016);
        const float normalAlignment = saturate(dot(neighborGuide.xyz, centerNormalUnit));
        const float alignmentSquared = normalAlignment * normalAlignment;
        const float alignmentQuartic = alignmentSquared * alignmentSquared;
        const float normalWeight = alignmentQuartic * alignmentQuartic;
        const float edgeWeight = depthWeight * normalWeight;
        const float combinedWeight = filterWeights[tapIndex] * edgeWeight;
        const float4 neighborSample = sharedRawRadianceAndSky[tileRow][tileColumn];
        weightedRadianceAndSkySum += neighborSample * combinedWeight;
        totalWeight += combinedWeight;

        if (tapIndex < 9u && edgeWeight > 0.25) {
            neighborhoodMinimum = min(neighborhoodMinimum, neighborSample);
            neighborhoodMaximum = max(neighborhoodMaximum, neighborSample);
        }
    }

    float4 spatiallyFiltered = totalWeight > 1.0e-5 ? (weightedRadianceAndSkySum / totalWeight) : centerRawSample;
    spatiallyFiltered = float4(sanitizeSdfGlobalIlluminationRadiance(spatiallyFiltered.rgb),
                               saturate(spatiallyFiltered.a));

    const uint flags = globalIlluminationUniforms.halfDimensionsAndFlags.w;
    const bool temporalActive = (flags & sdfGlobalIlluminationFlagTemporalActive) != 0u;
    const bool resetHistory = (flags & sdfGlobalIlluminationFlagResetHistory) != 0u;
    float4 resolvedSample = spatiallyFiltered;

    if (temporalActive && !resetHistory) {
        const float2 currentHalfTextureCoordinate = (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * inverseHalfSize;
        const float2 motionVectorTargetSpace =
            temporalMotionVectorTexture.SampleLevel(currentHalfTextureCoordinate, 0.0).rg;
        const float2 previousHalfTextureCoordinate =
            currentHalfTextureCoordinate +
            motionVectorTargetSpace * globalIlluminationUniforms.motionVectorScaleAndInverseTargetSize.xy;

        const float2 minimumViewportTextureCoordinate =
            (float2(minimumViewportHalf) + float2(0.5, 0.5)) * inverseHalfSize;
        const float2 maximumViewportTextureCoordinate =
            (float2(maximumViewportHalf) + float2(0.5, 0.5)) * inverseHalfSize;
        const bool previousInBounds =
            all(previousHalfTextureCoordinate >= minimumViewportTextureCoordinate - inverseHalfSize * 0.5) &&
            all(previousHalfTextureCoordinate <= maximumViewportTextureCoordinate + inverseHalfSize * 0.5);

        if (previousInBounds) {
            // Reconstruct expected previous-frame opaque linear depth directly against opaque-only
            // previousGuideNormalAndDepthTexture so translucent water depth never contaminates GI disocclusion.
            const float2 viewportOriginPixels = cameraFrame.viewportOriginAndInverseSize.xy;
            const float2 clampedRepresentativePixel = clamp(
                float2(threadIdentifier.xy) * 2.0 + float2(1.0, 1.0), viewportOriginPixels + float2(0.5, 0.5),
                viewportOriginPixels + float2(max(cameraFrame.viewportExtentAndReserved.xy, uint2(1u, 1u))) -
                    float2(0.5, 0.5));
            const float2 viewportFraction =
                (clampedRepresentativePixel - viewportOriginPixels) * cameraFrame.viewportOriginAndInverseSize.zw;
            const float2 screenNormalizedDevice =
                float2(viewportFraction.x * 2.0 - 1.0, 1.0 - viewportFraction.y * 2.0);
            const float2 unjitteredNormalizedDevice =
                screenNormalizedDevice - cameraFrame.subPixelJitterNormalizedDeviceAndPixels.xy;
            const float3 eyeRelativeRay =
                cameraFrame.viewLookAndNearPlaneMeters.xyz +
                cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * unjitteredNormalizedDevice.x +
                cameraFrame.viewUpScaledAndReserved.xyz * unjitteredNormalizedDevice.y;
            const float3 eyeRelativePositionMeters = eyeRelativeRay * centerDepthMeters;
            const float expectedPreviousOpaqueLinearDepthMeters =
                dot(globalIlluminationUniforms.previousClipDepthRow.xyz, eyeRelativePositionMeters) +
                globalIlluminationUniforms.previousClipDepthRow.w;
            const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);

            if (expectedPreviousOpaqueLinearDepthMeters > nearPlaneMeters * 0.5) {
                const float2 clampedPreviousTextureCoordinate = clamp(
                    previousHalfTextureCoordinate, minimumViewportTextureCoordinate, maximumViewportTextureCoordinate);
                const float2 continuousPreviousHalfTexel =
                    clampedPreviousTextureCoordinate * float2(float(halfWidth), float(halfHeight)) - float2(0.5, 0.5);
                const int2 basePreviousHalfTexel = int2(floor(continuousPreviousHalfTexel));
                const float depthToleranceMeters = max(0.06 * expectedPreviousOpaqueLinearDepthMeters, 0.25);

                float temporalConfidence = 0.0;
                [unroll]
                for (int offsetY = 0; offsetY <= 1; ++offsetY) {
                    [unroll]
                    for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                        const int2 sampleTexel = clamp(basePreviousHalfTexel + int2(offsetX, offsetY),
                                                       minimumViewportHalf, maximumViewportHalf);
                        const uint previousGuideWord = previousGuideNormalAndDepthTexture.Load(int3(sampleTexel, 0));
                        float3 previousNormalUnit;
                        float previousGuideDepthMeters;
                        unpackSdfGuideNormalAndDepthUint(previousGuideWord, previousNormalUnit,
                                                         previousGuideDepthMeters);
                        if (previousGuideDepthMeters > 1.0e-4) {
                            const float depthErrorMeters =
                                abs(previousGuideDepthMeters - expectedPreviousOpaqueLinearDepthMeters);
                            const float depthConfidence =
                                1.0 - smoothstep(depthToleranceMeters, depthToleranceMeters * 2.5, depthErrorMeters);
                            const float normalAgreement =
                                smoothstep(0.65, 0.92, dot(centerNormalUnit, previousNormalUnit));
                            temporalConfidence = max(temporalConfidence, depthConfidence * normalAgreement);
                        }
                    }
                }

                if (temporalConfidence > 1.0e-3) {
                    const float4 rawPreviousHistory =
                        previousHistoryRadianceTexture.SampleLevel(clampedPreviousTextureCoordinate, 0.0);
                    const float4 sanitizedHistory = float4(
                        sanitizeSdfGlobalIlluminationRadiance(rawPreviousHistory.rgb), saturate(rawPreviousHistory.a));
                    const float4 envelopeMinimum = min(neighborhoodMinimum, spatiallyFiltered);
                    const float4 envelopeMaximum = max(neighborhoodMaximum, spatiallyFiltered);
                    const float4 envelopeMargin =
                        max((envelopeMaximum - envelopeMinimum) * 0.25, float4(0.03, 0.03, 0.03, 0.08));
                    const float4 clampedHistory =
                        clamp(sanitizedHistory, max(envelopeMinimum - envelopeMargin, float4(0.0, 0.0, 0.0, 0.0)),
                              min(envelopeMaximum + envelopeMargin,
                                  float4(sdfGlobalIlluminationMaximumSafeRadiance,
                                         sdfGlobalIlluminationMaximumSafeRadiance,
                                         sdfGlobalIlluminationMaximumSafeRadiance, 1.0)));

                    const float historyRampWeight =
                        1.0 / max(globalIlluminationUniforms.inverseHalfSizeAndParameters.z + 1.0, 1.0);
                    const float convergedAlpha =
                        max(globalIlluminationUniforms.coneTracingParameters.z, historyRampWeight);
                    const float currentSampleWeight = lerp(1.0, convergedAlpha, temporalConfidence);
                    resolvedSample = lerp(clampedHistory, spatiallyFiltered, currentSampleWeight);
                }
            }
        }
    }

    resolvedHistoryOutputTexture.Store(
        threadIdentifier.xy, float4(sanitizeSdfGlobalIlluminationRadiance(resolvedSample.rgb),
                                    saturate(resolvedSample.a)));
}
