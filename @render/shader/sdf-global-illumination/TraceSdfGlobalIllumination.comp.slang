// Pass 1 of Band A (0..142 m) 1-Bounce 3D SDF Cone-Traced Global Illumination: half-resolution 4-cone
// cosine-weighted hemisphere tracing over the 4-ring Sparse SDF Brick Pool + SurfaceLightingClipmap outgoing
// radiance with world-locked deterministic static cones (TAA off) and golden-ratio spatiotemporal rotation (TAA on).
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "sdf-global-illumination/SdfGlobalIlluminationCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Sampler2DArray surfaceClipmapHeightRadianceTexture : register(t1, space0) : register(s1, space0);
Sampler2DArray surfaceClipmapHeightEmissionTexture : register(t2, space0) : register(s2, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t3, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t4, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t5, space0);
WTexture2D<float4> rawRadianceAndSkyOutput : register(u0, space1);
WTexture2D<uint> currentGuideNormalAndDepthOutput : register(u1, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
ConstantBuffer<SdfGlobalIlluminationUniforms> globalIlluminationUniforms : register(b3, space2);
#else
// SDL Metal compute ABI binds uniforms first, then readonly storage buffers; sampled textures before storage textures.
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<SdfGlobalIlluminationUniforms> globalIlluminationUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Sampler3D sparseSdfBrickAtlas;
Sampler2DArray surfaceClipmapHeightRadianceTexture;
Sampler2DArray surfaceClipmapHeightEmissionTexture;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<float4> rawRadianceAndSkyOutput;
WTexture2D<uint> currentGuideNormalAndDepthOutput;
#endif

uint loadSdfGlobalIlluminationDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint4 loadSdfGlobalIlluminationResolvedWord0(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load4(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0;
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint halfWidth = globalIlluminationUniforms.halfDimensionsAndFlags.x;
    const uint halfHeight = globalIlluminationUniforms.halfDimensionsAndFlags.y;
    if (threadIdentifier.x >= halfWidth || threadIdentifier.y >= halfHeight) {
        return;
    }

    const uint2 halfCoordinate = threadIdentifier.xy;
    const uint4 activeBounds = globalIlluminationUniforms.activeHalfViewportBounds;
    if (halfCoordinate.x < activeBounds.x || halfCoordinate.y < activeBounds.y || halfCoordinate.x > activeBounds.z ||
        halfCoordinate.y > activeBounds.w || (gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u) {
        rawRadianceAndSkyOutput.Store(halfCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        currentGuideNormalAndDepthOutput.Store(halfCoordinate, 0u);
        return;
    }

    const uint targetWidth = max(cameraFrame.targetAndViewportDimensions.x, 1u);
    const uint targetHeight = max(cameraFrame.targetAndViewportDimensions.y, 1u);
    const uint2 viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    const uint2 viewportExclusiveEnd = viewportOrigin + cameraFrame.viewportExtentAndReserved.xy;
    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float bandAMaximumDistanceMeters = max(globalIlluminationUniforms.inverseHalfSizeAndParameters.w, 136.0);

    // Fast path: select foreground-closest depth in the 2x2 quad from the compact 4 B/px depth buffer first,
    // loading the 32 B/px resolvedSurfaceBuffer only once for the winning pixel (4x fewer DRAM reads!).
    uint2 closestPixelCoordinate = uint2(0u, 0u);
    uint closestLinearIndex = 0u;
    uint closestDepthBits = 0u;
    [unroll]
    for (uint offsetY = 0u; offsetY < 2u; ++offsetY) {
        [unroll]
        for (uint offsetX = 0u; offsetX < 2u; ++offsetX) {
            const uint2 candidatePixel = halfCoordinate * 2u + uint2(offsetX, offsetY);
            if (candidatePixel.x < viewportOrigin.x || candidatePixel.y < viewportOrigin.y ||
                candidatePixel.x >= viewportExclusiveEnd.x || candidatePixel.y >= viewportExclusiveEnd.y ||
                candidatePixel.x >= targetWidth || candidatePixel.y >= targetHeight) {
                continue;
            }
            const uint linearIndex = candidatePixel.y * targetWidth + candidatePixel.x;
            const uint depthBits = loadSdfGlobalIlluminationDepthBits(linearIndex);
            if (depthBits > closestDepthBits) {
                closestDepthBits = depthBits;
                closestPixelCoordinate = candidatePixel;
                closestLinearIndex = linearIndex;
            }
        }
    }

    if (closestDepthBits == 0u) {
        rawRadianceAndSkyOutput.Store(halfCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        currentGuideNormalAndDepthOutput.Store(halfCoordinate, 0u);
        return;
    }
    const float chosenLinearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(closestDepthBits), nearPlaneMeters, farPlaneMeters);
    if (chosenLinearDepthMeters >= bandAMaximumDistanceMeters) {
        rawRadianceAndSkyOutput.Store(halfCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        currentGuideNormalAndDepthOutput.Store(halfCoordinate, 0u);
        return;
    }
    const uint4 chosenWord0 = loadSdfGlobalIlluminationResolvedWord0(closestLinearIndex);
    const uint chosenChannelIdentifier = unpackResolvedSampleChannelIdentifier(chosenWord0.w);
    if (!isSdfGlobalIlluminationChannel(chosenChannelIdentifier)) {
        rawRadianceAndSkyOutput.Store(halfCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        currentGuideNormalAndDepthOutput.Store(halfCoordinate, 0u);
        return;
    }
    const uint2 chosenPixelCoordinate = closestPixelCoordinate;
    const uint chosenNormalWord = chosenWord0.x;
    const bool chosenIsVegetationTuft =
        chosenChannelIdentifier == visibilityChannelThreeDimensionalSurfel && (((chosenWord0.z >> 24u) & 0xFFu) > 127u);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(chosenPixelCoordinate, cameraFrame);
    const float3 surfaceOffsetFromEyeMeters = rayFrame.centerRay * chosenLinearDepthMeters;
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    if (eyeDistanceMeters >= bandAMaximumDistanceMeters) {
        rawRadianceAndSkyOutput.Store(halfCoordinate, float4(0.0, 0.0, 0.0, 1.0));
        currentGuideNormalAndDepthOutput.Store(halfCoordinate, 0u);
        return;
    }

    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters =
        surfaceOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 surfaceNormalUnit = unpackOctahedralUnitNormalSnorm16(chosenNormalWord);
    const float3 hitChartPointMeters =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);

    const float3 localEastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 localSouthTangentUnit = cross(localEastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit =
        normalize(float3(dot(surfaceNormalUnit, localEastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
                         dot(surfaceNormalUnit, localSouthTangentUnit)));
    const float3 hemisphereNormalChartUnit =
        chosenIsVegetationTuft ? normalize(lerp(surfaceNormalChartUnit, float3(0.0, 1.0, 0.0), 0.70))
                               : surfaceNormalChartUnit;

    // Resolve dominant direct light direction in chart coordinates for 1-tap hit-surface illumination validation.
    float3 dominantLightChartUnit;
    bool hasDominantDirectLight;
    resolveDominantLightDirectionChartUnit(
        surfaceUniforms.localEclipseGeometry.sunCenterAndRadius, surfaceUniforms.localSunAndCellsPerSide.xyz,
        surfaceUniforms.solarIrradianceAndLightingOptions.x, surfaceUniforms.localMoonDirectionAndIrradianceScale,
        planetCenteredPosition, radialUpUnit, localEastTangentUnit, localSouthTangentUnit, dominantLightChartUnit,
        hasDominantDirectLight);

    // Origin normal bias scales cleanly with voxel footprint so flat surfaces have zero self-occlusion.
    const uint originRingIndex = max(resolveFirstCandidateSparseSdfRing(gridUniforms, hitChartPointMeters), 1u);
    int3 unusedOriginBrick;
    uint3 unusedOriginDimensions;
    float originBrickEdgeMeters = 2.0;
    fetchSparseSdfRingDescriptor(gridUniforms, originRingIndex, unusedOriginBrick, unusedOriginDimensions,
                                 originBrickEdgeMeters);
    const float originVoxelSizeMeters = originBrickEdgeMeters * 0.125;
    const float baseOriginBiasMeters =
        clamp(max(0.42 + 0.008 * eyeDistanceMeters, 1.40 * originVoxelSizeMeters), 0.42, 1.45);
    const float3 coneOriginChartMeters = hitChartPointMeters + hemisphereNormalChartUnit * baseOriginBiasMeters +
                                         (chosenIsVegetationTuft ? float3(0.0, 0.35, 0.0) : float3(0.0, 0.0, 0.0));
    const float startDistanceMeters = max(1.05, 1.45 * originVoxelSizeMeters);
    const float maximumConeReachMeters = globalIlluminationUniforms.coneTracingParameters.x;
    const float coneTangentHalfAperture = globalIlluminationUniforms.coneTracingParameters.y;

    float3 basisTangent;
    float3 basisBitangent;
    buildDuffOrthonormalBasis(hemisphereNormalChartUnit, basisTangent, basisBitangent);

    const bool temporalActive =
        (globalIlluminationUniforms.halfDimensionsAndFlags.w & sdfGlobalIlluminationFlagTemporalActive) != 0u;
    const bool hasClipmapRadiance =
        (globalIlluminationUniforms.halfDimensionsAndFlags.w & sdfGlobalIlluminationFlagHasClipmapRadiance) != 0u;
    const bool hasThermalEmission =
        (globalIlluminationUniforms.halfDimensionsAndFlags.w & sdfGlobalIlluminationFlagHasThermalEmission) != 0u;
    const uint baseMinimumRingIndex = eyeDistanceMeters > 45.0 ? 2u : 1u;
    float azimuthOffsetRadians = 0.0;
    float apexTiltRadians = 0.0;
    if (temporalActive) {
        const float spatialNoise = evaluateSdfGlobalIlluminationInterleavedGradientNoise(halfCoordinate);
        const float temporalPhase = frac(float(globalIlluminationUniforms.halfDimensionsAndFlags.z) * 0.61803398875);
        azimuthOffsetRadians = frac(spatialNoise + temporalPhase) * 2.09439510;
        apexTiltRadians = 0.16;
    }

    // Equal-weight (0.25) 4-cone cosine-weighted hemisphere: apex [0..30 deg] + 3 side cones at cos(theta)=sqrt(0.375).
    static const float outerRingCosine = 0.61237244;
    static const float outerRingSine = 0.79056942;
    static const float twoPiOverThree = 2.09439510;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();
    float accumulatedSkyVisibility = 0.0;
    float3 accumulatedBounceIrradiance = float3(0.0, 0.0, 0.0);

    [unroll]
    for (uint coneIndex = 0u; coneIndex < 4u; ++coneIndex) {
        float3 coneDirectionChartUnit = hemisphereNormalChartUnit;
        if (coneIndex == 0u) {
            if (apexTiltRadians > 1.0e-4) {
                float apexSine;
                float apexCosine;
                sincos(azimuthOffsetRadians * 3.0, apexSine, apexCosine);
                coneDirectionChartUnit = normalize(
                    hemisphereNormalChartUnit * cos(apexTiltRadians) +
                    (basisTangent * apexCosine + basisBitangent * apexSine) * sin(apexTiltRadians));
            }
        } else {
            float azimuthSine;
            float azimuthCosine;
            sincos(azimuthOffsetRadians + float(coneIndex - 1u) * twoPiOverThree, azimuthSine, azimuthCosine);
            coneDirectionChartUnit = normalize(
                hemisphereNormalChartUnit * outerRingCosine +
                (basisTangent * azimuthCosine + basisBitangent * azimuthSine) * outerRingSine);
        }

        float coneTransmittance = 1.0;
        float3 coneBounceRadiance = float3(0.0, 0.0, 0.0);
        evaluateSingleSdfGlobalIlluminationCone(
            gridUniforms, surfaceUniforms.surfaceClipmap, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap,
            surfaceClipmapHeightRadianceTexture, surfaceClipmapHeightEmissionTexture, coneOriginChartMeters,
            coneDirectionChartUnit, dominantLightChartUnit, hasDominantDirectLight, hasClipmapRadiance,
            hasThermalEmission, baseMinimumRingIndex, coneTangentHalfAperture, startDistanceMeters,
            maximumConeReachMeters, indirectionCache, coneTransmittance, coneBounceRadiance);
        accumulatedSkyVisibility += coneTransmittance * 0.25;
        accumulatedBounceIrradiance += coneBounceRadiance * 0.25;
    }

    rawRadianceAndSkyOutput.Store(
        halfCoordinate, float4(sanitizeSdfGlobalIlluminationRadiance(accumulatedBounceIrradiance),
                               saturate(accumulatedSkyVisibility)));
    currentGuideNormalAndDepthOutput.Store(
        halfCoordinate, packSdfGuideNormalAndDepthUint(surfaceNormalUnit, chosenLinearDepthMeters));
}
