// Cohesive Path C Channel 7 Unified Visibility Resolve for winning 3D Surfels (271 lines): reconstructs analytical 3D
// ellipsoid normals & profile micro-shading, inherits underlying SDF terrain albedo/normal smoothly from root to tip,
// fades sub-pixel surfels (< 1.55 px) with Toksvig (2005) specular AA, and commits Channel 7 to resolvedSurfaceBuffer.
// References: Zwicker et al. (2001); Toksvig (2005); Evans (2015) (docs/credits.md).
#include "gpu-surfels/GpuSurfelProjection.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilitySurfelWinnerBuffer : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer surfelPoolBuffer : register(t2, space0);
ByteAddressBuffer brickSlotOriginBuffer : register(t3, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u1, space1);
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b2, space2);
#else
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
StructuredBuffer<uint> visibilitySurfelWinnerBuffer;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<GpuSurfelRecord> surfelPoolBuffer;
StructuredBuffer<float4> brickSlotOriginBuffer;
WTexture2D<uint2> visibilityPayloadTexture;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
#endif

uint loadSurfelWinnerIdentifier(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilitySurfelWinnerBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilitySurfelWinnerBuffer[pixelLinearIndex];
#endif
}

uint loadResolvedSurfelDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

GpuSurfelRecord loadResolvedSurfelRecord(uint surfelPoolIndex) {
#ifdef DERIVEAN_DXIL
    return surfelPoolBuffer.Load<GpuSurfelRecord>(surfelPoolIndex * gpuSurfelRecordByteStride);
#else
    return surfelPoolBuffer[surfelPoolIndex];
#endif
}

float4 loadResolvedSurfelBrickOrigin(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return brickSlotOriginBuffer.Load<float4>(slotIndex * gpuSurfelBrickSlotOriginByteStride);
#else
    return brickSlotOriginBuffer[slotIndex];
#endif
}

float3 computeChiseledClastFacetNormal(float3 localHitUnit, uint surfelPoolIndex, float3 tangentUnit, float3 normalUnit,
                                       float3 bitangentUnit, float3 ellipsoidNormalUnit) {
    const float hashA = float(hashSparseSdfInteger(surfelPoolIndex ^ 0x29384756u) & 0xFFFFu) * (1.0 / 65535.0) - 0.5;
    const float hashB = float(hashSparseSdfInteger(surfelPoolIndex ^ 0x61524334u) & 0xFFFFu) * (1.0 / 65535.0) - 0.5;
    const float3 quantizedLocal = normalize(round(localHitUnit * 2.25 + float3(hashA, 0.25, hashB)) + localHitUnit * 0.65);
    const float3 facetWorld = normalize(
        quantizedLocal.x * tangentUnit + quantizedLocal.y * normalUnit + quantizedLocal.z * bitangentUnit);
    return normalize(lerp(ellipsoidNormalUnit, facetWorld, 0.42));
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    if (threadIdentifier.x >= viewportExtent.x || threadIdentifier.y >= viewportExtent.y) {
        return;
    }
    const uint2 pixelCoordinate = threadIdentifier.xy + cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidth || pixelCoordinate.y >= targetHeight) {
        return;
    }

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidth + pixelCoordinate.x;
    const uint winnerIdentifier = loadSurfelWinnerIdentifier(pixelLinearIndex);
    if (winnerIdentifier == 0u || loadResolvedSurfelDepthBits(pixelLinearIndex) == 0u) {
        return;
    }

    const uint surfelPoolIndex = winnerIdentifier - 1u;
    const UnpackedGpuSurfel surfel = unpackGpuSurfelRecordWithOrigin(
        loadResolvedSurfelRecord(surfelPoolIndex), loadResolvedSurfelBrickOrigin(surfelPoolIndex >> 6u));
    const float elapsedSeconds = frameUniforms.observerChartAndElapsedSeconds.w;
    const EvaluatedSurfelProjection projection =
        evaluateSurfelScreenProjection(surfel, surfaceUniforms, cameraFrame, elapsedSeconds, true);
    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float3 inverseSemiAxesPerMeter = 1.0 / max(projection.effectiveSemiAxesMeters, float3(1.0e-4, 1.0e-4, 1.0e-4));

    float hitLinearDepthMeters = projection.linearCenterDepthMeters;
    float3 localHitUnit = float3(0.0, 1.0, 0.0);
    const bool hitEllipsoid = intersectOrientedSurfelEllipsoid(
        projection.centerEyeRelativeMeters, projection.tangentUnit, projection.normalUnit, projection.bitangentUnit,
        inverseSemiAxesPerMeter, rayFrame.centerRay, nearPlaneMeters, hitLinearDepthMeters, localHitUnit);
    const float localHitLength = hitEllipsoid ? length(localHitUnit) : 0.0;
    if (localHitLength > 1.0e-4) {
        localHitUnit /= localHitLength;
    } else {
        localHitUnit = float3(0.0, 1.0, 0.0);
    }

    const float3 rawEllipsoidNormal =
        (localHitUnit.x * inverseSemiAxesPerMeter.x) * projection.tangentUnit +
        (localHitUnit.y * inverseSemiAxesPerMeter.y) * projection.normalUnit +
        (localHitUnit.z * inverseSemiAxesPerMeter.z) * projection.bitangentUnit;
    const float rawNormalLength = length(rawEllipsoidNormal);
    const float3 ellipsoidNormalUnit =
        rawNormalLength > 1.0e-5 ? (rawEllipsoidNormal / rawNormalLength) : projection.normalUnit;

    // Remap above-ground root-to-tip height from the visible ground contact collar (localHitUnit.y ~= -0.12..+1.0).
    const float heightFraction = saturate((localHitUnit.y + 0.12) * (1.0 / 1.12));
    const float radialRimFactor = saturate(length(localHitUnit.xz));
    const bool clayGeometryModeEnabled = surfaceUniforms.regionalGeometry.w != 0u;
    float3 resolvedAlbedoRgb = surfel.linearAlbedoRgb;
    float resolvedRoughness = surfel.roughness;
    float3 resolvedNormalUnit = ellipsoidNormalUnit;
    float localOcclusion = 1.0;
    float cavityAmbientOcclusion = 1.0;
    float surfaceWetness = surfel.organicFoliage ? 0.0 : surfel.complianceOrWetness;

    if (clayGeometryModeEnabled) {
        resolvedAlbedoRgb = float3(0.42, 0.42, 0.42);
        resolvedRoughness = 0.86;
        localOcclusion = lerp(0.82, 1.0, heightFraction);
        cavityAmbientOcclusion = 1.0;
        surfaceWetness = 0.0;
    } else if (surfel.shapeProfileCode == gpuSurfelShapeProfileFoliageTuft) {
        resolvedNormalUnit = normalize(lerp(projection.normalUnit, ellipsoidNormalUnit, 0.22));
        const float seedAngle = float(surfelPoolIndex & 63u) * 0.6180339;
        const float microSprigVariation =
            0.93 + 0.11 * sin(localHitUnit.x * 5.2 + seedAngle) * cos(localHitUnit.z * 5.8 - seedAngle * 0.7);
        const float tipLift = lerp(0.84, 1.16, heightFraction) * microSprigVariation;
        const float warmTipShift = lerp(0.97, 1.05, heightFraction);
        resolvedAlbedoRgb = clamp(resolvedAlbedoRgb * tipLift * float3(warmTipShift, 1.02, 0.96),
                                  float3(0.008), float3(0.92));
        localOcclusion = lerp(0.82, 1.0, heightFraction);
        cavityAmbientOcclusion = lerp(0.76, 1.0, heightFraction);
    } else if (surfel.shapeProfileCode == gpuSurfelShapeProfileCushion) {
        const float seedPhase = float(surfelPoolIndex & 63u) * 0.7548776;
        const float microBumpX = sin(localHitUnit.x * 6.5 + seedPhase) * cos(localHitUnit.z * 5.0 - seedPhase) * 0.12;
        const float microBumpZ = cos(localHitUnit.z * 6.5 - seedPhase) * sin(localHitUnit.x * 5.0 + seedPhase) * 0.12;
        resolvedNormalUnit = normalize(lerp(projection.normalUnit, ellipsoidNormalUnit, 0.30) +
                                       projection.tangentUnit * microBumpX + projection.bitangentUnit * microBumpZ);
        const float tuftGrain = 0.95 + 0.08 * sin(localHitUnit.x * 5.5 + seedPhase) * cos(localHitUnit.z * 6.0);
        resolvedAlbedoRgb = clamp(resolvedAlbedoRgb * lerp(0.88, 1.08, heightFraction) * tuftGrain * (1.0 - 0.04 * radialRimFactor),
                                  float3(0.008), float3(0.92));
        localOcclusion = lerp(0.84, 1.0, heightFraction);
        cavityAmbientOcclusion = lerp(0.80, 1.0, heightFraction);
    } else if (surfel.shapeProfileCode == gpuSurfelShapeProfileGranularClast) {
        resolvedNormalUnit = computeChiseledClastFacetNormal(
            localHitUnit, surfelPoolIndex, projection.tangentUnit, projection.normalUnit, projection.bitangentUnit,
            ellipsoidNormalUnit);
        resolvedAlbedoRgb = clamp(resolvedAlbedoRgb * lerp(0.84, 1.08, heightFraction), float3(0.008), float3(0.94));
        localOcclusion = lerp(0.78, 1.0, heightFraction);
        cavityAmbientOcclusion = lerp(0.74, 1.0, heightFraction);
    } else {
        resolvedNormalUnit = normalize(lerp(projection.normalUnit, ellipsoidNormalUnit, 0.30));
        resolvedAlbedoRgb = clamp(resolvedAlbedoRgb * lerp(0.88, 1.05, heightFraction), float3(0.008), float3(0.94));
        localOcclusion = lerp(0.82, 1.0, heightFraction);
        cavityAmbientOcclusion = lerp(0.78, 1.0, heightFraction);
    }

    const float3 viewDirectionUnit = normalize(-rayFrame.centerRay);
    const float normalDotView = dot(resolvedNormalUnit, viewDirectionUnit);
    if ((!surfel.organicFoliage || clayGeometryModeEnabled) && normalDotView < 0.05) {
        resolvedNormalUnit = normalize(resolvedNormalUnit + viewDirectionUnit * (0.05 - normalDotView));
    }

    // Smooth root-to-tip inheritance + sub-pixel (< 1.55 px) fade into pre-resolved underlying Band A SDF terrain so
    // grass tufts, cushions, litter, and embedded clasts emerge organically out of the substrate with zero harsh edge.
    const float maximumAllowedDiameterPixels = computeMaximumAllowedSurfelDiameterPixels(cameraFrame);
    const float farCoverageFade = smoothstep(0.65, 1.55, projection.projectedDiameterPixels);
    const float nearCoverageFade =
        1.0 - smoothstep(maximumAllowedDiameterPixels * 0.78, maximumAllowedDiameterPixels,
                         projection.projectedDiameterPixels);
    const float coverageFade = farCoverageFade * nearCoverageFade;
    float unresolvedNormalVariance =
        coverageFade * (1.0 - smoothstep(1.15, 3.80, projection.projectedDiameterPixels)) * 0.14;
    bool resolvedOrganicFoliage = !clayGeometryModeEnabled && surfel.organicFoliage;

    const ResolvedSurfaceSample previousSample = resolvedSurfaceBuffer[pixelLinearIndex];
    const uint previousChannel = unpackResolvedSampleChannelIdentifier(previousSample.word0.w);
    const bool hasUnderlyingTerrainSample =
        previousChannel == visibilityChannelSparseSignedDistanceField ||
        previousChannel == visibilityChannelGpuTerrainMeshlet;
    if (hasUnderlyingTerrainSample) {
        const float3 previousNormalUnit = unpackOctahedralUnitNormalSnorm16(previousSample.word0.x);
        float3 previousAlbedoRgb = float3(0.0, 0.0, 0.0);
        float previousOcclusion = 1.0;
        unpackGamma2AlbedoAndOcclusionUnorm8x4(previousSample.word0.y, previousAlbedoRgb, previousOcclusion);
        const float4 previousOptics = unpackUnorm8x4Words(previousSample.word0.z);

        // Guard root-to-tip terrain inheritance by both macro-normal alignment and pixel footprint coherence so
        // foreground ridge-crest surfels never inherit distant background albedos across occlusion silhouettes.
        const float previousHorizontalFootprintMeters = max(unpackHalf2Words(previousSample.word1.x).x, 1.0e-4);
        const float surfelPixelFootprintMeters = max(
            max(projection.effectiveSemiAxesMeters.x, projection.effectiveSemiAxesMeters.z) * 2.0 /
                max(projection.projectedDiameterPixels, 1.0),
            1.0e-3);
        const float footprintCoherenceGate =
            1.0 - smoothstep(surfelPixelFootprintMeters * 2.5, surfelPixelFootprintMeters * 6.0,
                             previousHorizontalFootprintMeters);
        const float substrateNormalAlignment =
            smoothstep(0.08, 0.50, dot(previousNormalUnit, projection.normalUnit)) * footprintCoherenceGate;
        const bool isGranularClastProfile = (surfel.shapeProfileCode == gpuSurfelShapeProfileGranularClast);
        const float rootAlbedoBlend =
            (isGranularClastProfile ? ((1.0 - smoothstep(0.06, 0.54, heightFraction)) * 0.78)
                                    : ((1.0 - smoothstep(0.08, 0.66, heightFraction)) * 0.94)) *
            substrateNormalAlignment;
        const float rootNormalBlend =
            (isGranularClastProfile ? ((1.0 - smoothstep(0.08, 0.58, heightFraction)) * 0.88)
                                    : ((1.0 - smoothstep(0.10, 0.74, heightFraction)) * 0.96)) *
            substrateNormalAlignment;

        if (rootAlbedoBlend > 1.0e-3 || rootNormalBlend > 1.0e-3) {
            resolvedAlbedoRgb = max(lerp(resolvedAlbedoRgb, previousAlbedoRgb, rootAlbedoBlend), float3(0.008));
            resolvedNormalUnit = normalize(lerp(resolvedNormalUnit, previousNormalUnit, rootNormalBlend));
            resolvedRoughness = lerp(resolvedRoughness, previousOptics.x, rootAlbedoBlend * 0.85);
            surfaceWetness = lerp(surfaceWetness, previousOptics.y,
                                  rootAlbedoBlend * (surfel.organicFoliage ? 0.35 : 0.90));
            localOcclusion = lerp(localOcclusion, saturate(previousOcclusion), rootAlbedoBlend * 0.65);
        }

        if (coverageFade < 0.999) {
            const float normalDivergence = 1.0 - saturate(dot(resolvedNormalUnit, previousNormalUnit));
            // Bimodal normal mixture variance 1 - |w*n1 + (1-w)*n2|^2 = 2*w*(1-w)*(1 - dot(n1, n2)) vanishes at w -> 0, 1.
            unresolvedNormalVariance += coverageFade * (1.0 - coverageFade) * normalDivergence * 1.10;
            resolvedAlbedoRgb = max(lerp(previousAlbedoRgb, resolvedAlbedoRgb, coverageFade), float3(0.008));
            resolvedNormalUnit = normalize(lerp(previousNormalUnit, resolvedNormalUnit, coverageFade));
            resolvedRoughness = lerp(previousOptics.x, resolvedRoughness, coverageFade);
            localOcclusion = lerp(saturate(previousOcclusion), localOcclusion, coverageFade);
            cavityAmbientOcclusion = lerp(1.0, cavityAmbientOcclusion, coverageFade);
            surfaceWetness = lerp(previousOptics.y, surfaceWetness, coverageFade);
            resolvedOrganicFoliage = resolvedOrganicFoliage && (coverageFade > 0.35);
        }
    }

    // Defer Toksvig (2005) roughness widening to evaluateDielectricSolidSurfaceRadiance so it applies exactly once.
    resolvedRoughness = clamp(resolvedRoughness, 0.12, 0.98);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(resolvedNormalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(resolvedAlbedoRgb, localOcclusion),
        packUnorm8x4Words(float4(resolvedRoughness, heightFraction, cavityAmbientOcclusion,
                                 resolvedOrganicFoliage ? 1.0 : 0.0)),
        packResolvedSampleTemperatureAndChannel(0.0, 0.0, false, visibilityChannelThreeDimensionalSurfel));
    sample.word1 = uint4(
        packHalf2Words(float2(surfaceWetness, unresolvedNormalVariance)),
        0u,
        0u,
        0u);

    visibilityPayloadTexture.Store(
        pixelCoordinate,
        uint2((visibilityChannelThreeDimensionalSurfel << visibilityChannelShiftBits) |
                  (surfelPoolIndex & visibilityDrawIdentifierMask),
              winnerIdentifier));
    resolvedSurfaceBuffer[pixelLinearIndex] = sample;
}
