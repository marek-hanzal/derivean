// Cohesive GPU-driven 32x32 TBDR-aligned SIMD wave/subgroup tile classifier for Deferred Visibility Buffer shading (283 lines):
// 256 threads/group (2x2 coalesced pixels/thread) reduce each tile via hardware WaveActiveBitOr / WaveActiveAnyTrue
// + wave-leader groupshared merge, drop 100% empty-sky tiles, verify Sparse Virtual Terrain Texturing residency,
// scalarize matter classes, and emit 6 specialized indirect draw bins.
// References: Karis, Stubbe & Wihlidal (2021) UE5 Nanite; Sousa, Geffroy & Lazarov (2020) id Tech 7 (docs/credits.md).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t1, space0);
ByteAddressBuffer virtualTerrainStateBuffer : register(t2, space0);
ByteAddressBuffer virtualTerrainPageTableBuffer : register(t3, space0);
RWStructuredBuffer<uint> indirectDrawCommands : register(u0, space1);
RWStructuredBuffer<uint> classifiedTileRecords : register(u1, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<DeferredTileClassificationUniforms> classificationUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<DeferredTileClassificationUniforms> classificationUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(1, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(2, 0)]] StructuredBuffer<VirtualTerrainTexturingUniforms> virtualTerrainStateBuffer;
[[vk::binding(3, 0)]] StructuredBuffer<uint> virtualTerrainPageTableBuffer;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> indirectDrawCommands;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> classifiedTileRecords;
#endif

groupshared uint sharedTileChannelMask;
groupshared uint sharedTilePrimaryMatterMask;
groupshared uint sharedTileSecondaryMatterMask;
groupshared uint sharedTileFeatureFlags;
groupshared uint sharedTileAnyInvalidInBounds;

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

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint groupThreadIndex : SV_GroupIndex) {
    if (groupThreadIndex == 0u) {
        sharedTileChannelMask = 0u;
        sharedTilePrimaryMatterMask = 0u;
        sharedTileSecondaryMatterMask = 0u;
        sharedTileFeatureFlags = 0u;
        sharedTileAnyInvalidInBounds = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const uint2 targetDimensions = cameraFrame.targetAndViewportDimensions.xy;
    const uint2 viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const uint2 tileOriginLocal = groupIdentifier.xy * deferredShadingTileSizePixels;
    const float lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz);
    const bool frameHasActiveMoon = (lunarIrradianceScale > 1.0e-5) && (moonDirectionLength > 1.0e-5);
    const float3 moonDirectionUnit = frameHasActiveMoon
        ? (surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength)
        : float3(0.0, -1.0, 0.0);
    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float2 inverseViewportSize = cameraFrame.viewportOriginAndInverseSize.zw;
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

    [unroll]
    for (uint subTileRowIndex = 0u; subTileRowIndex < 2u; ++subTileRowIndex) {
        const uint localY = tileOriginLocal.y + groupThreadIdentifier.y + subTileRowIndex * 16u;
        const uint pixelY = viewportOrigin.y + localY;
        const bool rowInBounds = localY < viewportExtent.y && pixelY < targetDimensions.y;
        const float normalizedDeviceCoordinateY = 1.0 - (float(localY) + 0.5) * inverseViewportSize.y * 2.0;
        const float3 rowBaseRay =
            cameraFrame.viewLookAndNearPlaneMeters.xyz +
            cameraFrame.viewUpScaledAndReserved.xyz * normalizedDeviceCoordinateY;
        const uint rowPixelOffset = pixelY * targetDimensions.x;
        [unroll]
        for (uint subTileColumnIndex = 0u; subTileColumnIndex < 2u; ++subTileColumnIndex) {
            const uint localX = tileOriginLocal.x + groupThreadIdentifier.x + subTileColumnIndex * 16u;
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
            if (channelIdentifier == visibilityChannelGpuTerrainMeshlet) {
                const float linearViewDepthMeters =
                    convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
                const float normalizedDeviceCoordinateX = (float(localX) + 0.5) * inverseViewportSize.x * 2.0 - 1.0;
                const float3 eyeRelativeRay =
                    rowBaseRay + cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDeviceCoordinateX;
                const float3 surfaceOffsetFromEyeMeters = eyeRelativeRay * linearViewDepthMeters;
                const float3 surfacePointMeters =
                    surfaceOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
                const float3 radialUpUnit =
                    surfacePointMeters * rsqrt(max(dot(surfacePointMeters, surfacePointMeters), 1.0));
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

                const bool laneNearGlint =
                    linearViewDepthMeters < 60.0 && dot(surfaceOffsetFromEyeMeters, surfaceOffsetFromEyeMeters) < 3600.0;
                if (laneNearGlint) {
                    laneFeatureFlags |= deferredWaveFeatureNearGlintDistance;
                    if (surfaceTemperatureKelvin < 276.5) {
                        laneFeatureFlags |= deferredWaveFeatureColdNearSurface;
                    }
                }
                uint virtualTerrainFlags = deferredWaveFeatureNotFullVirtualTerrain;
                if (virtualTerrainActive) {
                    const float3 materialCoordinatesMeters = reconstructChartCoordinatesFromEyeRelative(
                        surfaceOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);
                    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
                    virtualTerrainFlags = evaluateLaneVirtualTerrainResidencyFlags(
                        virtualTerrainStateBuffer, virtualTerrainPageTableBuffer, virtualTerrainObserverRange,
                        virtualTerrainAtlasMetrics, sample, materialCoordinatesMeters, normalDotRadialUp,
                        eyeDistanceMeters);
                }
                laneFeatureFlags |= virtualTerrainFlags;

                // Evaluate lightweight PBR/wetness/cryosphere flags for non-full-SVT lanes so partial-SVT dry mountain
                // tiles route to FastDryTriplanar instead of heavy GeneralFastFroxel.
                if ((virtualTerrainFlags & deferredWaveFeatureNotFullVirtualTerrain) != 0u || laneNearGlint) {
                    uint primaryClass = 0u;
                    uint secondaryClass = 0u;
                    float secondaryBlend = 0.0;
                    unpackResolvedMatterClassesAndBlend(sample.word1.z, primaryClass, secondaryClass, secondaryBlend);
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
    const bool frameAllowsFastDaylightTerrain =
        (surfaceUniforms.regionalGeometry.w == 0u) && (surfaceUniforms.regionalGeometry.y == 0u) &&
        (surfaceUniforms.flashlightDirectionAndPower.w <= 0.001);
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

    const uint tileCapacityPerBin = classificationUniforms.dimensionsAndCapacity.x;
    uint tileSlotInBin = 0u;
    InterlockedAdd(indirectDrawCommands[selectedBinIndex * 4u + 1u], 1u, tileSlotInBin);
    if (tileSlotInBin < tileCapacityPerBin) {
        classifiedTileRecords[selectedBinIndex * tileCapacityPerBin + tileSlotInBin] =
            packDeferredClassifiedTileRecord(groupIdentifier.x, groupIdentifier.y, uniformPrimaryClass,
                                             uniformSecondaryClass, tileAllValid, tileHasCurvature);
    }
}
