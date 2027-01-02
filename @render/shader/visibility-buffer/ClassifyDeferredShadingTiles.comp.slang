// Cohesive GPU-driven 32x32 TBDR-aligned SIMD wave/subgroup tile classifier with Motion- & Fog-Guided Variable Rate
// Shading (VRS) promotion (517 lines): 256 threads/group (contiguous 2x2 quad/thread) reduce each tile via hardware
// WaveActiveBitOr/Min/Max + wave-leader groupshared merge, drop 100% empty-sky tiles, verify SVT residency, protect
// the inner 45% central fovea and all silhouette/normal/contrast/emissive/glint/shadow edges at 1x1, and promote
// fast-moving peripheral or deeply fogged smooth terrain tiles to 2x2 coarse bins (6..11) + composite bin (12).
// References: Karis, Stubbe & Wihlidal (2021) UE5 Nanite; Sousa, Geffroy & Lazarov (2020) id Tech 7;
// Yang et al. (2019, I3D); Vaidyanathan et al. (2014, HPG) (docs/credits.md).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VariableRateShadingTileHelpers.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> aerialPerspectiveOpticalDepthTexture : register(t0, space0) : register(s0, space0);
Sampler2D<half4> contactShadowBentNormalTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t3, space0);
ByteAddressBuffer virtualTerrainStateBuffer : register(t4, space0);
ByteAddressBuffer virtualTerrainPageTableBuffer : register(t5, space0);
RWStructuredBuffer<uint> indirectDrawCommands : register(u0, space1);
RWStructuredBuffer<uint> classifiedTileRecords : register(u1, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<DeferredTileClassificationUniforms> classificationUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<DeferredTileClassificationUniforms> classificationUniforms;
[[vk::binding(0, 0)]] Sampler3D<half4> aerialPerspectiveOpticalDepthTexture;
[[vk::binding(1, 0)]] Sampler2D<half4> contactShadowBentNormalTexture;
[[vk::binding(2, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(3, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(4, 0)]] StructuredBuffer<VirtualTerrainTexturingUniforms> virtualTerrainStateBuffer;
[[vk::binding(5, 0)]] StructuredBuffer<uint> virtualTerrainPageTableBuffer;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> indirectDrawCommands;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> classifiedTileRecords;
#endif

groupshared uint sharedTileChannelMask;
groupshared uint sharedTilePrimaryMatterMask;
groupshared uint sharedTileSecondaryMatterMask;
groupshared uint sharedTileFeatureFlags;
groupshared uint sharedTileAnyInvalidInBounds;
groupshared uint sharedTileVariableRateDisallowFlags;
groupshared uint sharedTileMinimumMotionBits;
groupshared uint sharedTileMinimumEyeDistanceBits;
groupshared uint sharedTileMaximumSurfaceRadiusBits;
groupshared uint sharedTileMinimumSunFacingOrdered;
groupshared uint sharedTileMaximumSunFacingOrdered;
groupshared uint sharedTileMinimumContactShadowBits;
groupshared uint sharedTileMaximumContactShadowBits;
groupshared float sharedQuadLogDepth[256];
groupshared uint sharedQuadPackedNormal[256];
groupshared float sharedQuadAlbedoLuminance[256];

uint loadClassifierDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

ResolvedSurfaceSample loadClassifierResolvedSample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load<ResolvedSurfaceSample>(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex];
#endif
}

void appendClassifiedTileRecord(uint binIndex, uint tileCapacityPerBin, uint packedTileRecord) {
    uint tileSlotInBin = 0u;
    InterlockedAdd(indirectDrawCommands[binIndex * 4u + 1u], 1u, tileSlotInBin);
    if (tileSlotInBin < tileCapacityPerBin) {
        classifiedTileRecords[binIndex * tileCapacityPerBin + tileSlotInBin] = packedTileRecord;
    }
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint groupThreadIndex : SV_GroupIndex) {
    const uint2 targetDimensions = cameraFrame.targetAndViewportDimensions.xy;
    const uint2 viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const uint2 tileOriginLocal = groupIdentifier.xy * deferredShadingTileSizePixels;
    const float2 viewportExtentFloat = float2(max(viewportExtent, uint2(1u, 1u)));
    const float2 inverseViewportSize = cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 inverseTargetSize = float2(1.0, 1.0) / float2(max(targetDimensions, uint2(1u, 1u)));

    const uint classificationFlags = classificationUniforms.dimensionsAndCapacity.w;
    const bool variableRateEnabled = (classificationFlags & variableRateFlagEnabled) != 0u;
    const bool hasValidPreviousCamera = (classificationFlags & variableRateFlagHasValidPreviousCamera) != 0u;
    const bool contactShadowsActive = (classificationFlags & variableRateFlagContactShadowsActive) != 0u;
    const bool frameAllowsFastDaylightTerrain =
        (surfaceUniforms.regionalGeometry.w == 0u) && (surfaceUniforms.regionalGeometry.y == 0u) &&
        (surfaceUniforms.flashlightDirectionAndPower.w <= 0.001);
    const bool tileIsFullInterior =
        (tileOriginLocal.x + deferredShadingTileSizePixels <= viewportExtent.x) &&
        (tileOriginLocal.y + deferredShadingTileSizePixels <= viewportExtent.y) &&
        (viewportOrigin.x + tileOriginLocal.x + deferredShadingTileSizePixels <= targetDimensions.x) &&
        (viewportOrigin.y + tileOriginLocal.y + deferredShadingTileSizePixels <= targetDimensions.y);
    const bool tileTouchesFovea = doesTileTouchFoveaEllipse(
        tileOriginLocal, viewportExtentFloat, inverseViewportSize,
        classificationUniforms.cameraDisplacementAndFoveaRadius.w);
    // Threadgroup-uniform predicate: foveal tiles, partial border tiles, clay/flashlight frames, and VRS-off frames
    // bypass all variable-rate discontinuity and motion/fog checks with zero extra barrier or texture overhead.
    const bool evaluateVariableRateShading =
        variableRateEnabled && frameAllowsFastDaylightTerrain && tileIsFullInterior && !tileTouchesFovea;

    if (groupThreadIndex == 0u) {
        sharedTileChannelMask = 0u;
        sharedTilePrimaryMatterMask = 0u;
        sharedTileSecondaryMatterMask = 0u;
        sharedTileFeatureFlags = 0u;
        sharedTileAnyInvalidInBounds = 0u;
        sharedTileVariableRateDisallowFlags = 0u;
        sharedTileMinimumMotionBits = asuint(1.0e9);
        sharedTileMinimumEyeDistanceBits = asuint(1.0e9);
        sharedTileMaximumSurfaceRadiusBits = 0u;
        sharedTileMinimumSunFacingOrdered = asuint(1.0);
        sharedTileMaximumSunFacingOrdered = 0u;
        sharedTileMinimumContactShadowBits = asuint(1.0);
        sharedTileMaximumContactShadowBits = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const float lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz);
    const bool frameHasActiveMoon = (lunarIrradianceScale > 1.0e-5) && (moonDirectionLength > 1.0e-5);
    const float3 moonDirectionUnit = frameHasActiveMoon
        ? (surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength)
        : float3(0.0, -1.0, 0.0);
    const float sunDirectionLength = length(surfaceUniforms.localSunAndCellsPerSide.xyz);
    const float3 sunDirectionUnit = sunDirectionLength > 1.0e-5
        ? (surfaceUniforms.localSunAndCellsPerSide.xyz / sunDirectionLength)
        : float3(0.0, 1.0, 0.0);
    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float4 virtualTerrainAtlasMetrics = loadVirtualTerrainAtlasMetricsAndActiveFlag(virtualTerrainStateBuffer);
    const bool virtualTerrainActive = virtualTerrainAtlasMetrics.w >= 0.5;
    const float4 virtualTerrainObserverRange = virtualTerrainActive
        ? loadVirtualTerrainObserverChartAndRange(virtualTerrainStateBuffer)
        : float4(0.0, 0.0, 0.0, 0.0);

    uint laneChannelBit = 0u;
    uint lanePrimaryMatterBit = 0u;
    uint laneSecondaryMatterBit = 0u;
    uint laneAnySecondaryMatterBit = 0u;
    uint laneFeatureFlags = 0u;
    bool laneInvalidInBounds = false;

    uint laneVariableRateDisallowFlags = 0u;
    float laneMinimumMotionPixels = 1.0e9;
    float laneMinimumEyeDistanceMeters = 1.0e9;
    float laneMaximumSurfaceRadiusMeters = 0.0;
    float laneMinimumSunFacingNormalized = 1.0;
    float laneMaximumSunFacingNormalized = 0.0;
    float quadOriginLogDepth = 0.0;
    uint quadOriginPackedNormal = 0u;
    float3 quadOriginNormalUnit = float3(0.0, 1.0, 0.0);
    float quadOriginAlbedoLuminance = 0.0;
    bool quadOriginValidTerrain = false;

    [unroll]
    for (uint quadRowIndex = 0u; quadRowIndex < 2u; ++quadRowIndex) {
        const uint localY = tileOriginLocal.y + groupThreadIdentifier.y * 2u + quadRowIndex;
        const uint pixelY = viewportOrigin.y + localY;
        const bool rowInBounds = localY < viewportExtent.y && pixelY < targetDimensions.y;
        const float normalizedDeviceCoordinateY = 1.0 - (float(localY) + 0.5) * inverseViewportSize.y * 2.0;
        const float3 rowBaseRay =
            cameraFrame.viewLookAndNearPlaneMeters.xyz +
            cameraFrame.viewUpScaledAndReserved.xyz * normalizedDeviceCoordinateY;
        const uint rowPixelOffset = pixelY * targetDimensions.x;
        [unroll]
        for (uint quadColumnIndex = 0u; quadColumnIndex < 2u; ++quadColumnIndex) {
            const uint localX = tileOriginLocal.x + groupThreadIdentifier.x * 2u + quadColumnIndex;
            const uint pixelX = viewportOrigin.x + localX;
            if (!rowInBounds || localX >= viewportExtent.x || pixelX >= targetDimensions.x) {
                continue;
            }
            const uint pixelLinearIndex = rowPixelOffset + pixelX;
            const uint depthBits = loadClassifierDepthBits(pixelLinearIndex);
            if (depthBits == 0u) {
                laneInvalidInBounds = true;
                continue;
            }
            const ResolvedSurfaceSample sample = loadClassifierResolvedSample(pixelLinearIndex);
            const uint channelIdentifier = unpackResolvedSampleChannelIdentifier(sample.word0.w);
            if (channelIdentifier == visibilityChannelEmptySky) {
                laneInvalidInBounds = true;
                continue;
            }
            laneChannelBit |= (1u << channelIdentifier);
            const bool isGpuTerrainMeshlet = (channelIdentifier == visibilityChannelGpuTerrainMeshlet);
            const bool isSparseSignedDistanceField = (channelIdentifier == visibilityChannelSparseSignedDistanceField);
            if (isGpuTerrainMeshlet || (evaluateVariableRateShading && isSparseSignedDistanceField)) {
                const float linearViewDepthMeters =
                    convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
                const float normalizedDeviceCoordinateX = (float(localX) + 0.5) * inverseViewportSize.x * 2.0 - 1.0;
                const float3 eyeRelativeRay =
                    rowBaseRay + cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDeviceCoordinateX;
                const float3 surfaceOffsetFromEyeMeters = eyeRelativeRay * linearViewDepthMeters;
                const float3 surfacePointMeters =
                    surfaceOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
                const float surfacePointLengthSquared = max(dot(surfacePointMeters, surfacePointMeters), 1.0);
                const float inverseSurfaceRadius = rsqrt(surfacePointLengthSquared);
                const float3 radialUpUnit = surfacePointMeters * inverseSurfaceRadius;
                const float3 surfaceNormalUnit = unpackOctahedralNormalSnorm16x2(sample.word0.x);
                const float normalDotRadialUp = dot(surfaceNormalUnit, radialUpUnit);

                const float surfaceTemperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
                if ((((sample.word0.w >> 24u) & 1u) != 0u) ||
                    surfaceTemperatureKelvin > kBlackbodyVisibilityStartKelvin) {
                    laneFeatureFlags |= deferredWaveFeatureThermalEmission;
                }
                if (frameHasActiveMoon && dot(radialUpUnit, moonDirectionUnit) > -0.02) {
                    laneFeatureFlags |= deferredWaveFeatureDirectMoonVisible;
                }

                const float eyeDistanceSquared = dot(surfaceOffsetFromEyeMeters, surfaceOffsetFromEyeMeters);
                const bool laneNearGlint = linearViewDepthMeters < 60.0 && eyeDistanceSquared < 3600.0;
                if (laneNearGlint) {
                    laneFeatureFlags |= deferredWaveFeatureNearGlintDistance;
                    if (surfaceTemperatureKelvin < 276.5) {
                        laneFeatureFlags |= deferredWaveFeatureColdNearSurface;
                    }
                }
                if (isGpuTerrainMeshlet) {
                    uint virtualTerrainFlags = deferredWaveFeatureNotFullVirtualTerrain;
                    if (virtualTerrainActive) {
                        const float3 materialCoordinatesMeters = reconstructChartCoordinatesFromEyeRelative(
                            surfaceOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);
                        const float eyeDistanceMeters = max(sqrt(eyeDistanceSquared), 1.0e-5);
                        virtualTerrainFlags = evaluateLaneVirtualTerrainResidencyFlags(
                            virtualTerrainStateBuffer, virtualTerrainPageTableBuffer, virtualTerrainObserverRange,
                            virtualTerrainAtlasMetrics, sample, materialCoordinatesMeters, normalDotRadialUp,
                            eyeDistanceMeters);
                    }
                    laneFeatureFlags |= virtualTerrainFlags;

                    if ((virtualTerrainFlags & deferredWaveFeatureNotFullVirtualTerrain) != 0u || laneNearGlint) {
                        uint primaryClass = 0u;
                        uint secondaryClass = 0u;
                        float secondaryBlend = 0.0;
                        unpackResolvedMatterClassesAndBlend(sample.word1.z, primaryClass, secondaryClass,
                                                            secondaryBlend);
                        const uint clampedPrimaryClass = min(primaryClass, surfaceMatterClassCount - 1u);
                        const uint clampedSecondaryClass = min(secondaryClass, surfaceMatterClassCount - 1u);
                        lanePrimaryMatterBit |= (1u << clampedPrimaryClass);
                        if (secondaryBlend > 0.0 && clampedSecondaryClass != clampedPrimaryClass) {
                            laneAnySecondaryMatterBit |= (1u << clampedSecondaryClass);
                            if (secondaryBlend > 0.035) {
                                laneSecondaryMatterBit |= (1u << clampedSecondaryClass);
                            }
                        }
                        laneFeatureFlags |= evaluateDeferredTerrainLaneFeatureFlags(
                            sample, clampedPrimaryClass, clampedSecondaryClass, secondaryBlend, surfaceNormalUnit,
                            radialUpUnit, normalDotRadialUp, linearViewDepthMeters, surfaceOffsetFromEyeMeters);
                    }
                }

                if (evaluateVariableRateShading) {
                    const float eyeDistanceMeters = max(sqrt(eyeDistanceSquared), 1.0e-5);
                    const float surfaceRadiusMeters = surfacePointLengthSquared * inverseSurfaceRadius;
                    const float pixelLogDepth = log2(max(linearViewDepthMeters, 0.05));
                    const float pixelAlbedoLuminance = unpackApproximatePerceptualAlbedoLuminance(sample.word0.y);
                    const float sunFacingNormalized = saturate(dot(surfaceNormalUnit, sunDirectionUnit) * 0.5 + 0.5);
                    laneMinimumEyeDistanceMeters = min(laneMinimumEyeDistanceMeters, eyeDistanceMeters);
                    laneMaximumSurfaceRadiusMeters = max(laneMaximumSurfaceRadiusMeters, surfaceRadiusMeters);
                    laneMinimumSunFacingNormalized = min(laneMinimumSunFacingNormalized, sunFacingNormalized);
                    laneMaximumSunFacingNormalized = max(laneMaximumSunFacingNormalized, sunFacingNormalized);
                    laneVariableRateDisallowFlags |=
                        evaluatePixelVariableRateDisallowFlags(sample, linearViewDepthMeters);
                    if (quadRowIndex == 0u && quadColumnIndex == 0u) {
                        quadOriginLogDepth = pixelLogDepth;
                        quadOriginPackedNormal = sample.word0.x;
                        quadOriginNormalUnit = surfaceNormalUnit;
                        quadOriginAlbedoLuminance = pixelAlbedoLuminance;
                        quadOriginValidTerrain = true;
                        if (hasValidPreviousCamera) {
                            const float motionSpeedPixels = evaluatePixelMotionSpeedPixels(
                                surfaceOffsetFromEyeMeters, float2(float(localX) + 0.5, float(localY) + 0.5),
                                viewportExtentFloat, inverseViewportSize,
                                classificationUniforms.previousUnjitteredViewProjection,
                                classificationUniforms.cameraDisplacementAndFoveaRadius.xyz,
                                classificationUniforms.variableRateThresholdsAndJitter.zw);
                            laneMinimumMotionPixels = min(laneMinimumMotionPixels, motionSpeedPixels);
                        }
                    } else if (quadOriginValidTerrain) {
                        const float normalDotLimit = (quadRowIndex == 1u && quadColumnIndex == 1u)
                            ? variableRateIntraQuadDiagonalNormalDotThreshold
                            : variableRateIntraQuadNormalDotThreshold;
                        laneVariableRateDisallowFlags |= evaluateQuadNeighborPairDiscontinuity(
                            quadOriginLogDepth, pixelLogDepth, quadOriginNormalUnit, surfaceNormalUnit,
                            quadOriginAlbedoLuminance, pixelAlbedoLuminance, variableRateIntraQuadLogDepthThreshold,
                            normalDotLimit);
                    }
                }
            }
        }
    }

    if (evaluateVariableRateShading) {
        sharedQuadLogDepth[groupThreadIndex] = quadOriginLogDepth;
        sharedQuadPackedNormal[groupThreadIndex] = quadOriginPackedNormal;
        sharedQuadAlbedoLuminance[groupThreadIndex] = quadOriginAlbedoLuminance;
        float laneMinimumContactShadow = 1.0;
        float laneMaximumContactShadow = 0.0;
        if (contactShadowsActive && (((groupThreadIdentifier.x | groupThreadIdentifier.y) & 1u) == 0u)) {
            const float2 quadSampleCoordinate =
                (float2(viewportOrigin + tileOriginLocal + groupThreadIdentifier.xy * 2u) + float2(1.0, 1.0)) *
                inverseTargetSize;
            const float sampledContactShadow =
                float(saturate(contactShadowBentNormalTexture.SampleLevel(quadSampleCoordinate, 0.0).w));
            laneMinimumContactShadow = sampledContactShadow;
            laneMaximumContactShadow = sampledContactShadow;
        }
        const float waveMinimumMotion = WaveActiveMin(laneMinimumMotionPixels);
        const float waveMinimumEyeDistance = WaveActiveMin(laneMinimumEyeDistanceMeters);
        const float waveMaximumSurfaceRadius = WaveActiveMax(laneMaximumSurfaceRadiusMeters);
        const float waveMinimumSunFacing = WaveActiveMin(laneMinimumSunFacingNormalized);
        const float waveMaximumSunFacing = WaveActiveMax(laneMaximumSunFacingNormalized);
        const float waveMinimumContactShadow = WaveActiveMin(laneMinimumContactShadow);
        const float waveMaximumContactShadow = WaveActiveMax(laneMaximumContactShadow);
        const uint waveInitialDisallowFlags = WaveActiveBitOr(laneVariableRateDisallowFlags);
        if (WaveIsFirstLane()) {
            if (waveInitialDisallowFlags != 0u) {
                InterlockedOr(sharedTileVariableRateDisallowFlags, waveInitialDisallowFlags);
            }
            InterlockedMin(sharedTileMinimumMotionBits, asuint(max(waveMinimumMotion, 0.0)));
            InterlockedMin(sharedTileMinimumEyeDistanceBits, asuint(max(waveMinimumEyeDistance, 0.0)));
            InterlockedMax(sharedTileMaximumSurfaceRadiusBits, asuint(max(waveMaximumSurfaceRadius, 0.0)));
            InterlockedMin(sharedTileMinimumSunFacingOrdered, asuint(waveMinimumSunFacing));
            InterlockedMax(sharedTileMaximumSunFacingOrdered, asuint(waveMaximumSunFacing));
            InterlockedMin(sharedTileMinimumContactShadowBits, asuint(waveMinimumContactShadow));
            InterlockedMax(sharedTileMaximumContactShadowBits, asuint(waveMaximumContactShadow));
        }
    }

    // Hardware SIMD wave/subgroup reduction (compiles to Metal simd_or/simd_any, DXIL WaveActive*, SPIR-V GroupNonUniform).
    const uint waveChannelMask = WaveActiveBitOr(laneChannelBit);
    const uint wavePrimaryMask = WaveActiveBitOr(lanePrimaryMatterBit);
    const uint waveSecondaryMask = WaveActiveBitOr(laneSecondaryMatterBit);
    const uint waveAnySecondaryMask = WaveActiveBitOr(laneAnySecondaryMatterBit);
    uint waveFeatureFlags = WaveActiveBitOr(laneFeatureFlags);
    if (WaveIsFirstLane()) {
        if (hasAnyCryosphereMatterClassInBitMask(wavePrimaryMask | waveAnySecondaryMask)) {
            waveFeatureFlags |= deferredWaveFeatureCryosphere;
        }
    }
    const uint waveAnyInvalid = WaveActiveAnyTrue(laneInvalidInBounds) ? 1u : 0u;
    if (WaveIsFirstLane()) {
        if (waveChannelMask != 0u) {
            InterlockedOr(sharedTileChannelMask, waveChannelMask);
        }
        if (wavePrimaryMask != 0u) {
            InterlockedOr(sharedTilePrimaryMatterMask, wavePrimaryMask);
        }
        if (waveSecondaryMask != 0u) {
            InterlockedOr(sharedTileSecondaryMatterMask, waveSecondaryMask);
        }
        if (waveFeatureFlags != 0u) {
            InterlockedOr(sharedTileFeatureFlags, waveFeatureFlags);
        }
        if (waveAnyInvalid != 0u) {
            InterlockedOr(sharedTileAnyInvalidInBounds, waveAnyInvalid);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    if (evaluateVariableRateShading) {
        uint interQuadDisallowFlags = 0u;
        if (sharedTileAnyInvalidInBounds == 0u && sharedTileVariableRateDisallowFlags == 0u) {
            const uint quadX = groupThreadIdentifier.x;
            const uint quadY = groupThreadIdentifier.y;
            const float centerLogDepth = sharedQuadLogDepth[groupThreadIndex];
            const float3 centerNormalUnit = unpackOctahedralNormalSnorm16x2(sharedQuadPackedNormal[groupThreadIndex]);
            const float centerLuminance = sharedQuadAlbedoLuminance[groupThreadIndex];
            if (quadX + 1u < 16u) {
                const uint rightIndex = groupThreadIndex + 1u;
                interQuadDisallowFlags |= evaluateQuadNeighborPairDiscontinuity(
                    centerLogDepth, sharedQuadLogDepth[rightIndex], centerNormalUnit,
                    unpackOctahedralNormalSnorm16x2(sharedQuadPackedNormal[rightIndex]), centerLuminance,
                    sharedQuadAlbedoLuminance[rightIndex], variableRateInterQuadLogDepthStepThreshold,
                    variableRateInterQuadNormalDotThreshold);
                if (quadX > 0u) {
                    const float horizontalSecondDifference =
                        abs(sharedQuadLogDepth[groupThreadIndex - 1u] - 2.0 * centerLogDepth +
                            sharedQuadLogDepth[rightIndex]);
                    if (horizontalSecondDifference > variableRateInterQuadSecondDerivativeThreshold) {
                        interQuadDisallowFlags |= variableRateDisallowSilhouetteDepth;
                    }
                }
            }
            if (quadY + 1u < 16u) {
                const uint downIndex = groupThreadIndex + 16u;
                interQuadDisallowFlags |= evaluateQuadNeighborPairDiscontinuity(
                    centerLogDepth, sharedQuadLogDepth[downIndex], centerNormalUnit,
                    unpackOctahedralNormalSnorm16x2(sharedQuadPackedNormal[downIndex]), centerLuminance,
                    sharedQuadAlbedoLuminance[downIndex], variableRateInterQuadLogDepthStepThreshold,
                    variableRateInterQuadNormalDotThreshold);
                if (quadY > 0u) {
                    const float verticalSecondDifference =
                        abs(sharedQuadLogDepth[groupThreadIndex - 16u] - 2.0 * centerLogDepth +
                            sharedQuadLogDepth[downIndex]);
                    if (verticalSecondDifference > variableRateInterQuadSecondDerivativeThreshold) {
                        interQuadDisallowFlags |= variableRateDisallowSilhouetteDepth;
                    }
                }
            }
        }
        const uint waveInterQuadDisallow = WaveActiveBitOr(interQuadDisallowFlags);
        if (WaveIsFirstLane() && waveInterQuadDisallow != 0u) {
            InterlockedOr(sharedTileVariableRateDisallowFlags, waveInterQuadDisallow);
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupThreadIndex != 0u) {
        return;
    }
    if (groupIdentifier.x >= classificationUniforms.dimensionsAndCapacity.y ||
        groupIdentifier.y >= classificationUniforms.dimensionsAndCapacity.z) {
        return;
    }
    const uint tileChannelMask = sharedTileChannelMask;
    if (tileChannelMask == 0u) {
        // 100% empty-sky tile: emit zero vertices and zero fragment invocations.
        return;
    }

    const uint tileFeatureFlags = sharedTileFeatureFlags;
    const bool tileAllValid = (sharedTileAnyInvalidInBounds == 0u);
    const bool tileHasCurvature = (tileFeatureFlags & deferredWaveFeatureCurvature) != 0u;
    const uint uniformPrimaryClass = resolveUniformMatterClassFromBitMask(sharedTilePrimaryMatterMask);
    const uint uniformSecondaryClass = resolveUniformMatterClassFromBitMask(sharedTileSecondaryMatterMask);

    const bool pureMeshletTerrain = (tileChannelMask == (1u << visibilityChannelGpuTerrainMeshlet));
    const bool nonEmissiveDaylightMeshlet =
        pureMeshletTerrain && frameAllowsFastDaylightTerrain &&
        ((tileFeatureFlags & (deferredWaveFeatureThermalEmission | deferredWaveFeatureDirectMoonVisible)) == 0u);

    uint selectedBinIndex = deferredTileBinGeneral;
    if (nonEmissiveDaylightMeshlet) {
        const bool tileFullPrimaryVirtualTerrain =
            (tileFeatureFlags & (deferredWaveFeatureNotFullVirtualTerrain | deferredWaveFeatureNearGlintDistance)) == 0u;
        const bool tileZeroVirtualTerrain = (tileFeatureFlags & deferredWaveFeatureHasAnyVirtualTerrain) == 0u;
        if (tileFullPrimaryVirtualTerrain) {
            selectedBinIndex = deferredTileBinFastVirtualTerrain;
        } else if ((tileFeatureFlags & (deferredWaveFeatureCryosphere | deferredWaveFeatureColdNearSurface)) == 0u) {
            const bool horizontalNoSteep =
                (tileFeatureFlags & (deferredWaveFeatureSteepSlope | deferredWaveFeatureNonHorizontalTriplanar)) == 0u;
            const bool hasAnyWetnessOrWater =
                (tileFeatureFlags & (deferredWaveFeatureWetness | deferredWaveFeatureWaterContact)) != 0u;
            const bool hasDistinctSecondary = (tileFeatureFlags & deferredWaveFeatureNonZeroSecondaryBlend) != 0u;
            const bool hasNearGlintDistance = (tileFeatureFlags & deferredWaveFeatureNearGlintDistance) != 0u;
            if (!hasAnyWetnessOrWater) {
                if (tileZeroVirtualTerrain && horizontalNoSteep) {
                    selectedBinIndex = hasDistinctSecondary ? deferredTileBinFastDryDualHorizontal
                                                            : deferredTileBinFastDrySingleHorizontal;
                } else {
                    selectedBinIndex = deferredTileBinFastDryTriplanar;
                }
            } else if (tileZeroVirtualTerrain && horizontalNoSteep && !hasDistinctSecondary && !hasNearGlintDistance) {
                selectedBinIndex = deferredTileBinFastWetSingleHorizontal;
            }
        }
    }

    const uint packedRecord = packDeferredClassifiedTileRecord(
        groupIdentifier.x, groupIdentifier.y, uniformPrimaryClass, uniformSecondaryClass, tileAllValid,
        tileHasCurvature);
    const uint tileCapacityPerBin = classificationUniforms.dimensionsAndCapacity.x;

    const uint terrainOnlyChannelBits =
        (1u << visibilityChannelGpuTerrainMeshlet) | (1u << visibilityChannelSparseSignedDistanceField);
    const bool pureTerrainChannels = (tileChannelMask & ~terrainOnlyChannelBits) == 0u;
    const bool nonEmissiveDaylightTerrain =
        pureTerrainChannels && frameAllowsFastDaylightTerrain &&
        ((tileFeatureFlags & (deferredWaveFeatureThermalEmission | deferredWaveFeatureDirectMoonVisible)) == 0u);
    const bool tileEligibleForCoarseVariableRate =
        evaluateVariableRateShading && nonEmissiveDaylightTerrain && tileAllValid &&
        ((tileFeatureFlags & deferredWaveFeatureColdNearSurface) == 0u) &&
        (sharedTileVariableRateDisallowFlags == 0u);
    if (tileEligibleForCoarseVariableRate) {
        const float minimumSunFacingDot = asfloat(sharedTileMinimumSunFacingOrdered) * 2.0 - 1.0;
        const float maximumSunFacingDot = asfloat(sharedTileMaximumSunFacingOrdered) * 2.0 - 1.0;
        const bool crossesTerminatorShadowEdge = (minimumSunFacingDot < 0.06) && (maximumSunFacingDot > 0.02);
        const float contactShadowRange =
            asfloat(sharedTileMaximumContactShadowBits) - asfloat(sharedTileMinimumContactShadowBits);
        const bool crossesContactShadowEdge =
            contactShadowsActive && (contactShadowRange > variableRateShadowEdgeContactRangeThreshold);
        if (!crossesTerminatorShadowEdge && !crossesContactShadowEdge) {
            const float tileMinimumMotionPixels = asfloat(sharedTileMinimumMotionBits);
            const float motionThresholdPixels = max(classificationUniforms.variableRateThresholdsAndJitter.x, 0.25);
            bool promoteToCoarse = hasValidPreviousCamera && (tileMinimumMotionPixels >= motionThresholdPixels);
            if (!promoteToCoarse && ((classificationFlags & variableRateFlagAerialLookupActive) != 0u)) {
                const float tileFogTransmittance = evaluateConservativeTileFogTransmittance(
                    aerialPerspectiveOpticalDepthTexture, classificationUniforms.atmosphereLookup, surfaceUniforms,
                    float2(viewportOrigin + tileOriginLocal), asfloat(sharedTileMinimumEyeDistanceBits),
                    asfloat(sharedTileMaximumSurfaceRadiusBits));
                promoteToCoarse =
                    tileFogTransmittance <= classificationUniforms.variableRateThresholdsAndJitter.y;
            }
            if (promoteToCoarse) {
                appendClassifiedTileRecord(deferredFullRateTileBinCount + selectedBinIndex, tileCapacityPerBin,
                                           packedRecord);
                appendClassifiedTileRecord(deferredTileBinCoarseVrsComposite, tileCapacityPerBin, packedRecord);
                return;
            }
        }
    }

    appendClassifiedTileRecord(selectedBinIndex, tileCapacityPerBin, packedRecord);
}
