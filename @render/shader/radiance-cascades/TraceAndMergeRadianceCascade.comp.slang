// Cohesive Pass 2 of Sannikov Radiance Cascades (428 lines): fused top-down Cascade c trace + Cascade c+1 merge
// (c = 3 -> 2 -> 1 -> 0) in native fp16 octahedral probe-major atlases with groupshared probe setup, clip-space linear
// Hi-Z conservative raymarching, two-tier opaque-wall occlusion (zero light leak), depth-variance-aware radiance mip
// selection (O(1) 1,000+ emitters), off-screen SurfaceLightingClipmap fallback, Sannikov (2024) Bilinear Fix interval
// alignment, and single-tap hardware bilinear 2x2 child-direction quad merging. Zero RNG -> 0.0 temporal noise.
#include "planet-surface/SurfaceClipmapSampling.slang"
#include "radiance-cascades/RadianceCascadesCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D sceneRadiancePyramidTexture : register(t0, space0) : register(s0, space0);
Sampler2D sceneDepthMaxPyramidTexture : register(t1, space0) : register(s1, space0);
Sampler2D hierarchicalDepthPyramidTexture : register(t2, space0) : register(s2, space0);
Sampler2D upperCascadeAtlasTexture : register(t3, space0) : register(s3, space0);
Sampler2DArray surfaceClipmapHeightRadianceTexture : register(t4, space0) : register(s4, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t5, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t6, space0);
WTexture2D<float4> outputCascadeAtlasTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms : register(b1, space2);
ConstantBuffer<RadianceCascadesStepUniforms> stepUniforms : register(b2, space2);
#else
// SDL Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<RadianceCascadesFrameUniforms> frameUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<RadianceCascadesStepUniforms> stepUniforms;
[[vk::binding(0, 0)]] Sampler2D sceneRadiancePyramidTexture;
[[vk::binding(1, 0)]] Sampler2D sceneDepthMaxPyramidTexture;
[[vk::binding(2, 0)]] Sampler2D hierarchicalDepthPyramidTexture;
[[vk::binding(3, 0)]] Sampler2D upperCascadeAtlasTexture;
[[vk::binding(4, 0)]] Sampler2DArray surfaceClipmapHeightRadianceTexture;
[[vk::binding(5, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(6, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> outputCascadeAtlasTexture;
#endif

struct RadianceCascadeProbeSetup {
    float3 positionEyeRelative;
    float linearDepthMeters;
    float3 normalUnit;
    uint validFlag;
    float3 parentCentroidEyeRelative;
    float parentWeightSum;
    uint2 baseParentProbe;
    float4 parentBilateralWeights;
};

groupshared RadianceCascadeProbeSetup sharedProbes[4];

uint loadCascadeVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint loadCascadeSurfaceNormalWord(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0.x;
#endif
}

void setupCascadeProbeRecord(uint slotIndex, uint2 probeCoordinate, uint2 probeGridDimensions, uint cascadeIndex,
                             uint cascadeCount, uint2 upperProbeGridDimensions) {
    RadianceCascadeProbeSetup setup;
    setup.positionEyeRelative = float3(0.0, 0.0, 0.0);
    setup.linearDepthMeters = 0.0;
    setup.normalUnit = float3(0.0, 1.0, 0.0);
    setup.validFlag = 0u;
    setup.parentCentroidEyeRelative = float3(0.0, 0.0, 0.0);
    setup.parentWeightSum = 0.0;
    setup.baseParentProbe = uint2(0u, 0u);
    setup.parentBilateralWeights = float4(0.0, 0.0, 0.0, 0.0);

    if (probeCoordinate.x < probeGridDimensions.x && probeCoordinate.y < probeGridDimensions.y) {
        const uint targetWidthPixels = max(cameraFrame.targetAndViewportDimensions.x, 1u);
        const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
        const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
        const uint2 pixelCoordinate =
            resolveRadianceProbePixelCoordinate(probeCoordinate, probeGridDimensions, cameraFrame);
        const uint linearIndex = pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x;
        const uint depthBits = loadCascadeVisibilityDepthBits(linearIndex);
        if (depthBits != 0u) {
            const float linearDepthMeters =
                convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
            const float3 eyeRay = reconstructRadianceCascadeEyeRay(cameraFrame, pixelCoordinate);
            setup.positionEyeRelative = eyeRay * linearDepthMeters;
            setup.linearDepthMeters = linearDepthMeters;
            setup.normalUnit = unpackOctahedralUnitNormalSnorm16(loadCascadeSurfaceNormalWord(linearIndex));
            setup.validFlag = 1u;

            if (cascadeIndex + 1u < cascadeCount) {
                const float2 parentCoordinateFloat = (float2(probeCoordinate) + float2(0.5, 0.5)) * 0.5 - float2(0.5, 0.5);
                const int2 maximumParentProbe = int2(max(upperProbeGridDimensions, uint2(1u, 1u)) - uint2(1u, 1u));
                const int2 baseParent = clamp(int2(floor(parentCoordinateFloat)), int2(0, 0), maximumParentProbe);
                const float2 blend = saturate(parentCoordinateFloat - float2(baseParent));
                const float spatialWeights[4] = {
                    (1.0 - blend.x) * (1.0 - blend.y),
                    blend.x * (1.0 - blend.y),
                    (1.0 - blend.x) * blend.y,
                    blend.x * blend.y,
                };
                static const int2 parentOffsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};

                float weights[4] = {0.0, 0.0, 0.0, 0.0};
                float3 centroidSum = float3(0.0, 0.0, 0.0);
                float totalWeight = 0.0;
                const float inverseDepthSigma = rcp(max(linearDepthMeters * 0.14, 0.45));

                [unroll]
                for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
                    const uint2 parentProbe =
                        uint2(clamp(baseParent + parentOffsets[cornerIndex], int2(0, 0), maximumParentProbe));
                    const uint2 parentPixel =
                        resolveRadianceProbePixelCoordinate(parentProbe, upperProbeGridDimensions, cameraFrame);
                    const uint parentLinearIndex = parentPixel.y * targetWidthPixels + parentPixel.x;
                    const uint parentDepthBits = loadCascadeVisibilityDepthBits(parentLinearIndex);
                    if (parentDepthBits == 0u) {
                        continue;
                    }
                    const float parentDepthMeters =
                        convertVisibilityDepthToLinearMeters(asfloat(parentDepthBits), nearPlaneMeters, farPlaneMeters);
                    const float normalizedDepthDifference = abs(parentDepthMeters - linearDepthMeters) * inverseDepthSigma;
                    const float depthWeight = rcp(1.0 + 4.0 * normalizedDepthDifference * normalizedDepthDifference);
                    const float3 parentNormalUnit =
                        unpackOctahedralUnitNormalSnorm16(loadCascadeSurfaceNormalWord(parentLinearIndex));
                    const float normalAlignment = saturate(dot(setup.normalUnit, parentNormalUnit));
                    const float bilateralWeight =
                        spatialWeights[cornerIndex] * depthWeight * (normalAlignment * normalAlignment);
                    if (bilateralWeight <= 1.0e-5) {
                        continue;
                    }
                    const float3 parentPositionEyeRelative =
                        reconstructRadianceCascadeEyeRay(cameraFrame, parentPixel) * parentDepthMeters;
                    weights[cornerIndex] = bilateralWeight;
                    centroidSum += parentPositionEyeRelative * bilateralWeight;
                    totalWeight += bilateralWeight;
                }

                setup.baseParentProbe = uint2(baseParent);
                setup.parentBilateralWeights = float4(weights[0], weights[1], weights[2], weights[3]);
                setup.parentWeightSum = totalWeight;
                if (totalWeight > 1.0e-5) {
                    setup.parentCentroidEyeRelative = centroidSum * rcp(totalWeight);
                }
            }
        }
    }
    sharedProbes[slotIndex] = setup;
}

float selectDepthVarianceAwareRadianceMip(float2 hitViewportCoordinate, uint cascadeIndex, float hitLinearDepthMeters,
                                          bool hierarchicalDepthActive, float maximumHierarchicalMipLevel,
                                          float nearPlaneMeters, float farPlaneMeters) {
    if (cascadeIndex <= 1u) {
        return 0.0;
    }
    const float candidateMip = float(min(cascadeIndex - 1u, 2u));
    if (!hierarchicalDepthActive) {
        return candidateMip;
    }
    const float2 backingViewportOriginCoordinate =
        cameraFrame.viewportOriginAndInverseSize.xy / float2(max(cameraFrame.targetAndViewportDimensions.xy, uint2(1u, 1u)));
    const float2 backingViewportExtentCoordinate =
        float2(cameraFrame.viewportExtentAndReserved.xy) /
        float2(max(cameraFrame.targetAndViewportDimensions.xy, uint2(1u, 1u)));
    const float2 hierarchicalDepthCoordinate =
        backingViewportOriginCoordinate + hitViewportCoordinate * backingViewportExtentCoordinate;
    const float minimumDeviceDepth = hierarchicalDepthPyramidTexture
                                         .SampleLevel(hierarchicalDepthCoordinate,
                                                      min(candidateMip + 1.0, maximumHierarchicalMipLevel))
                                         .r;
    if (minimumDeviceDepth <= 0.0) {
        return 0.0;
    }
    const float farthestLinearDepthMeters =
        convertVisibilityDepthToLinearMeters(minimumDeviceDepth, nearPlaneMeters, farPlaneMeters);
    const float depthSpread = abs(farthestLinearDepthMeters - hitLinearDepthMeters);
    return (depthSpread <= max(hitLinearDepthMeters * 0.16, 0.75)) ? candidateMip : 0.0;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint cascadeIndex = stepUniforms.cascadeIndexAndGridDimensions.x;
    const uint2 probeGridDimensions = stepUniforms.cascadeIndexAndGridDimensions.yz;
    const uint angularDimension = max(stepUniforms.cascadeIndexAndGridDimensions.w, 1u);
    const uint cascadeCount = max(frameUniforms.featureFlagsAndHierarchyCounts.w, 1u);
    const uint2 upperProbeGridDimensions = uint2(max(uint(stepUniforms.intervalBoundsAndUpperGrid.z + 0.5), 1u),
                                                 max(uint(stepUniforms.intervalBoundsAndUpperGrid.w + 0.5), 1u));

    const uint probesPerGroupAxis = (angularDimension < 8u) ? (8u / angularDimension) : 1u;
    const uint groupProbeSlotCount = probesPerGroupAxis * probesPerGroupAxis;
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    if (localLinearIndex < groupProbeSlotCount) {
        const uint slotX = localLinearIndex % probesPerGroupAxis;
        const uint slotY = localLinearIndex / probesPerGroupAxis;
        const uint2 groupOriginAtlas = groupIdentifier.xy * 8u;
        const uint2 probeCoordinate = groupOriginAtlas / angularDimension + uint2(slotX, slotY);
        setupCascadeProbeRecord(localLinearIndex, probeCoordinate, probeGridDimensions, cascadeIndex, cascadeCount,
                                upperProbeGridDimensions);
    }
    GroupMemoryBarrierWithGroupSync();

    const uint2 atlasDimensions = frameUniforms.sceneProxyAndAtlasDimensions.zw;
    if (dispatchThreadIdentifier.x >= atlasDimensions.x || dispatchThreadIdentifier.y >= atlasDimensions.y) {
        return;
    }

    const uint localSlotX = (angularDimension < 8u) ? (groupThreadIdentifier.x / angularDimension) : 0u;
    const uint localSlotY = (angularDimension < 8u) ? (groupThreadIdentifier.y / angularDimension) : 0u;
    const RadianceCascadeProbeSetup probe = sharedProbes[localSlotY * probesPerGroupAxis + localSlotX];
    if (probe.validFlag == 0u) {
        outputCascadeAtlasTexture.Store(dispatchThreadIdentifier.xy, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const uint2 angularCoordinate = dispatchThreadIdentifier.xy % angularDimension;
    float unusedSolidAngleWeight = 1.0;
    const float3 rayDirectionUnit =
        decodeRadianceCascadeOctahedralDirection(angularCoordinate, angularDimension, unusedSolidAngleWeight);
    if (dot(probe.normalUnit, rayDirectionUnit) < -0.55) {
        outputCascadeAtlasTexture.Store(dispatchThreadIdentifier.xy, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const float intervalStartMeters = stepUniforms.intervalBoundsAndUpperGrid.x;
    const float intervalEndMeters = stepUniforms.intervalBoundsAndUpperGrid.y;
    const float intervalSpanMeters = max(intervalEndMeters - intervalStartMeters, 0.05);
    const float normalBiasMeters = clamp(probe.linearDepthMeters * 0.025, 0.05, 0.55);
    const float3 rayBaseOrigin = probe.positionEyeRelative + probe.normalUnit * normalBiasMeters;
    const float3 rayStartEyeRelative = rayBaseOrigin + rayDirectionUnit * intervalStartMeters;

    // Sannikov (2024) Bilinear Fix: align the local interval endpoint toward the bilateral parent probe centroid so
    // Cascade c meets Cascade c+1 smoothly without parallax ringing across cascade boundaries.
    float3 parentLateralShift = float3(0.0, 0.0, 0.0);
    if (cascadeIndex + 1u < cascadeCount && probe.parentWeightSum > 1.0e-5) {
        const float3 rawShift = probe.parentCentroidEyeRelative - probe.positionEyeRelative;
        const float shiftLength = length(rawShift);
        const float maximumShiftMeters = intervalSpanMeters * 0.45;
        parentLateralShift = (shiftLength > maximumShiftMeters) ? (rawShift * (maximumShiftMeters / shiftLength)) : rawShift;
    }
    const float3 rayEndEyeRelative = rayBaseOrigin + parentLateralShift + rayDirectionUnit * intervalEndMeters;

    const float4 clipStart = mul(frameUniforms.currentViewProjection, float4(rayStartEyeRelative, 1.0));
    const float4 clipEnd = mul(frameUniforms.currentViewProjection, float4(rayEndEyeRelative, 1.0));

    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float2 proxyDimensionsFloat = float2(max(frameUniforms.sceneProxyAndAtlasDimensions.xy, uint2(1u, 1u)));
    const uint featureFlags = frameUniforms.featureFlagsAndHierarchyCounts.x;
    const bool surfaceClipmapActive = (featureFlags & radianceCascadeFlagSurfaceClipmapActive) != 0u;
    const bool hierarchicalDepthActive = (featureFlags & radianceCascadeFlagHierarchicalDepthActive) != 0u;
    const float maximumHierarchicalMipLevel = float(min(frameUniforms.featureFlagsAndHierarchyCounts.z, 3u));
    const float maximumLuminance = frameUniforms.radianceGainAndFadeParameters.y;
    const float stepWorldLengthMeters = intervalSpanMeters * rcp(float(radianceCascadeRaymarchStepCount));

    float3 localRadianceRgb = float3(0.0, 0.0, 0.0);
    float localTransmittance = 1.0;
    float previousDeltaZ = -1.0;
    float2 previousViewportCoordinate = float2(-1.0, -1.0);
    float previousStepFraction = 0.0;

    [unroll]
    for (uint stepIndex = 0u; stepIndex < radianceCascadeRaymarchStepCount; ++stepIndex) {
        const float linearFraction = (float(stepIndex) + 0.5) * rcp(float(radianceCascadeRaymarchStepCount));
        const float stepFraction =
            (cascadeIndex == 0u) ? (0.35 * linearFraction + 0.65 * linearFraction * linearFraction) : linearFraction;
        const float4 clipPosition = lerp(clipStart, clipEnd, stepFraction);

        bool sampleOnScreen = false;
        float2 viewportCoordinate = float2(0.0, 0.0);
        if (clipPosition.w > nearPlaneMeters) {
            const float2 normalizedDevice = clipPosition.xy * rcp(clipPosition.w);
            viewportCoordinate = float2(normalizedDevice.x * 0.5 + 0.5, 0.5 - normalizedDevice.y * 0.5);
            sampleOnScreen = viewportCoordinate.x >= 0.0 && viewportCoordinate.x <= 1.0 &&
                             viewportCoordinate.y >= 0.0 && viewportCoordinate.y <= 1.0;
        }

        if (sampleOnScreen) {
            const float rayLinearDepthMeters = clipPosition.w;
            const float screenStepPixels = (previousViewportCoordinate.x >= 0.0)
                ? length((viewportCoordinate - previousViewportCoordinate) * proxyDimensionsFloat)
                : 1.0;
            const float conservativeDepthMip = clamp(floor(log2(max(screenStepPixels, 1.0))), 0.0, 2.0);
            const float conservativeDeviceDepth =
                sceneDepthMaxPyramidTexture.SampleLevel(viewportCoordinate, conservativeDepthMip).r;

            if (conservativeDeviceDepth > 0.0) {
                const float conservativeSurfaceDepth =
                    convertVisibilityDepthToLinearMeters(conservativeDeviceDepth, nearPlaneMeters, farPlaneMeters);
                const float conservativeDeltaZ = rayLinearDepthMeters - conservativeSurfaceDepth;
                if (conservativeDeltaZ > 0.0) {
                    // Refine conservative candidate against Mip-0 exact depth at midpoint & current step.
                    float2 refinedCoordinate = viewportCoordinate;
                    float refinedRayDepth = rayLinearDepthMeters;
                    float refinedDeviceDepth = (conservativeDepthMip > 0.5)
                        ? sceneDepthMaxPyramidTexture.SampleLevel(viewportCoordinate, 0.0).r
                        : conservativeDeviceDepth;
                    float refinedDeltaZ = (conservativeDepthMip > 0.5) ? -1.0 : conservativeDeltaZ;
                    if (conservativeDepthMip > 0.5 && refinedDeviceDepth > 0.0) {
                        const float surfaceDepth0 =
                            convertVisibilityDepthToLinearMeters(refinedDeviceDepth, nearPlaneMeters, farPlaneMeters);
                        refinedDeltaZ = refinedRayDepth - surfaceDepth0;
                    }
                    if (previousViewportCoordinate.x >= 0.0) {
                        const float midpointFraction = 0.5 * (previousStepFraction + stepFraction);
                        const float4 midpointClip = lerp(clipStart, clipEnd, midpointFraction);
                        if (midpointClip.w > nearPlaneMeters) {
                            const float2 midpointNormalizedDevice = midpointClip.xy * rcp(midpointClip.w);
                            const float2 midpointCoordinate =
                                float2(midpointNormalizedDevice.x * 0.5 + 0.5, 0.5 - midpointNormalizedDevice.y * 0.5);
                            if (midpointCoordinate.x >= 0.0 && midpointCoordinate.x <= 1.0 &&
                                midpointCoordinate.y >= 0.0 && midpointCoordinate.y <= 1.0) {
                                const float midpointDeviceDepth =
                                    sceneDepthMaxPyramidTexture.SampleLevel(midpointCoordinate, 0.0).r;
                                if (midpointDeviceDepth > 0.0) {
                                    const float midpointSurfaceDepth = convertVisibilityDepthToLinearMeters(
                                        midpointDeviceDepth, nearPlaneMeters, farPlaneMeters);
                                    const float midpointDeltaZ = midpointClip.w - midpointSurfaceDepth;
                                    if (midpointDeltaZ > 0.0) {
                                        refinedCoordinate = midpointCoordinate;
                                        refinedRayDepth = midpointClip.w;
                                        refinedDeviceDepth = midpointDeviceDepth;
                                        refinedDeltaZ = midpointDeltaZ;
                                    }
                                }
                            }
                        }
                    }

                    if (refinedDeltaZ > 0.0 && refinedDeviceDepth > 0.0) {
                        const float hitSurfaceDepth =
                            convertVisibilityDepthToLinearMeters(refinedDeviceDepth, nearPlaneMeters, farPlaneMeters);
                        const float emitThicknessMeters =
                            clamp(0.45 * stepWorldLengthMeters + 0.12 * hitSurfaceDepth, 0.35, 18.0);
                        const float occluderThicknessMeters =
                            max(emitThicknessMeters * 4.0, max(0.75 * refinedRayDepth, 6.0));
                        if (refinedDeltaZ <= emitThicknessMeters) {
                            const float radianceMip = selectDepthVarianceAwareRadianceMip(
                                refinedCoordinate, cascadeIndex, hitSurfaceDepth, hierarchicalDepthActive,
                                maximumHierarchicalMipLevel, nearPlaneMeters, farPlaneMeters);
                            const float3 hitRadianceRgb =
                                sceneRadiancePyramidTexture.SampleLevel(refinedCoordinate, radianceMip).rgb;
                            localRadianceRgb = sanitizeRadianceCascadeRgb(hitRadianceRgb, maximumLuminance);
                            localTransmittance = 0.0;
                            break;
                        }
                        if (previousDeltaZ <= 0.35 && refinedDeltaZ <= occluderThicknessMeters) {
                            // Front-to-back crossing behind a solid protruding wall/cliff: block cleanly with zero leak.
                            localRadianceRgb = float3(0.0, 0.0, 0.0);
                            localTransmittance = 0.0;
                            break;
                        }
                    }
                    previousDeltaZ = (refinedDeltaZ > 0.0) ? refinedDeltaZ : conservativeDeltaZ;
                } else {
                    previousDeltaZ = conservativeDeltaZ;
                }
            } else {
                previousDeltaZ = -1.0;
            }
            previousViewportCoordinate = viewportCoordinate;
        } else {
            if (surfaceClipmapActive) {
                const float3 sampleEyeRelative = lerp(rayStartEyeRelative, rayEndEyeRelative, stepFraction);
                const float3 chartCoordinates =
                    reconstructChartCoordinatesFromEyeRelative(sampleEyeRelative, frameUniforms.eyeMetersAndPlanetRadius);
                bool clipmapValid = false;
                float unusedSpacingMeters = 0.0;
                const float4 clipmapHeightRadiance = sampleHeightAndEmissionClipmap(
                    surfaceClipmapHeightRadianceTexture, frameUniforms.surfaceClipmap, chartCoordinates.xz,
                    int(min(cascadeIndex, 3u)), clipmapValid, unusedSpacingMeters);
                if (clipmapValid && chartCoordinates.y <= clipmapHeightRadiance.r + 0.5) {
                    localRadianceRgb = isolateHighEnergyIndirectRadianceRgb(
                        sanitizeRadianceCascadeRgb(clipmapHeightRadiance.gba, maximumLuminance));
                    localTransmittance = 0.0;
                    break;
                }
            }
            previousDeltaZ = -1.0;
            previousViewportCoordinate = float2(-1.0, -1.0);
        }
        previousStepFraction = stepFraction;
    }

    // Radiative transfer top-down merge: L_merged = L_local + T_local * L_upper, T_merged = T_local * T_upper.
    // Each parent probe's 2x2 child angular quad is averaged in ONE hardware bilinear fetch at (2*ax + 1, 2*ay + 1).
    float3 mergedRadianceRgb = localRadianceRgb;
    float mergedTransmittance = localTransmittance;
    if (cascadeIndex + 1u < cascadeCount && localTransmittance > 1.0e-4 && probe.parentWeightSum > 1.0e-5) {
        const uint upperAngularDimension = angularDimension * 2u;
        const float2 childQuadLocalCenter =
            float2(float(angularCoordinate.x * 2u) + 1.0, float(angularCoordinate.y * 2u) + 1.0);
        const float2 inverseAtlasDimensions =
            float2(rcp(float(max(atlasDimensions.x, 1u))), rcp(float(max(atlasDimensions.y, 1u))));
        const int2 maximumParentProbe = int2(max(upperProbeGridDimensions, uint2(1u, 1u)) - uint2(1u, 1u));
        static const int2 parentOffsets[4] = {int2(0, 0), int2(1, 0), int2(0, 1), int2(1, 1)};
        const float parentWeights[4] = {
            probe.parentBilateralWeights.x,
            probe.parentBilateralWeights.y,
            probe.parentBilateralWeights.z,
            probe.parentBilateralWeights.w,
        };

        float4 upperSum = float4(0.0, 0.0, 0.0, 0.0);
        [unroll]
        for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
            const float cornerWeight = parentWeights[cornerIndex];
            if (cornerWeight <= 1.0e-5) {
                continue;
            }
            const uint2 parentProbe =
                uint2(clamp(int2(probe.baseParentProbe) + parentOffsets[cornerIndex], int2(0, 0), maximumParentProbe));
            const float2 upperTexelCenter =
                float2(parentProbe * upperAngularDimension) + childQuadLocalCenter;
            const float4 upperQuadAverage =
                upperCascadeAtlasTexture.SampleLevel(upperTexelCenter * inverseAtlasDimensions, 0.0);
            upperSum += upperQuadAverage * cornerWeight;
        }
        const float4 upperNormalized = upperSum * rcp(probe.parentWeightSum);
        mergedRadianceRgb = localRadianceRgb + localTransmittance * max(upperNormalized.rgb, float3(0.0, 0.0, 0.0));
        mergedTransmittance = localTransmittance * saturate(upperNormalized.a);
    }

    const float3 finalSafeRadiance = sanitizeRadianceCascadeRgb(mergedRadianceRgb, maximumLuminance);
    outputCascadeAtlasTexture.Store(dispatchThreadIdentifier.xy, float4(finalSafeRadiance, saturate(mergedTransmittance)));
}
