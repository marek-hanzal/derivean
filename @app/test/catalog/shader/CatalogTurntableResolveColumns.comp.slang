// Pass 3b (Dedicated Zero-Spill Prismatic Column Cluster Sharp Surface Resolve): delegates directly to the shared
// production VolumeStackColumnarFastCache local-star capture and zero-hash tap evaluator so catalog specimens and live
// planet Band A Pass 1c-A share identical columnar geometry, transverse fractures, recessed joint floor, and optics.

#include "planet-surface/SurfaceMatterClassTable.slang"
#include "sparse-sdf/VolumeStackColumnarFastCache.slang"
#include "CatalogTurntableGeologicalSchema.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
#endif

struct ColumnarStarCaptureResult {
    ColumnarCoolingTetrahedronCache cache;
    CatalogLandformMacroSample macroSample;
    float slopeGradient;
    float combinedSignedDistanceMeters;
    float jointCreviceProximity;
    float exposedColumnMask;
    float blockAlbedoModulation;
    float blockMineralTintBias;
};

ColumnarStarCaptureResult captureColumnarLocalStarAtPoint(
    CatalogTurntableFrameUniforms frameUniforms, CatalogSpecimenGeologicalUniforms geologicalUniforms,
    ColumnarCoolingFanWarpCache fanWarpCache, float3 fanOriginMeters, float3 capturePointMeters) {
    ColumnarStarCaptureResult capture = (ColumnarStarCaptureResult)0;
    capture.macroSample = evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, capturePointMeters.xz);
    const GpuColumnContextCell localContext = buildLocalLandformColumnContext(
        geologicalUniforms.columnContext, capture.macroSample, catalogSpecimenPrismaticColumnCluster);
    capture.slopeGradient = max(localContext.elevationAndWater.w, 0.0);
    const float baseSignedDistance = (capturePointMeters.y - capture.macroSample.solidBedElevationMeters) *
                                     rsqrt(1.0 + capture.slopeGradient * capture.slopeGradient);
    const float sculptedCenter = captureColumnarCoolingTetrahedronCacheWithFanOffset(
        geologicalUniforms.grid, capturePointMeters, baseSignedDistance, localContext, geologicalUniforms.recipe,
        fanWarpCache, capturePointMeters - fanOriginMeters, capture.macroSample.terrainGradientHorizontal, 1.0,
        capture.cache, capture.jointCreviceProximity, capture.exposedColumnMask, capture.blockAlbedoModulation,
        capture.blockMineralTintBias);
    const float centerCutout = evaluateRoundedBoxSignedDistanceMeters(
        capturePointMeters - frameUniforms.specimenCenterOffsetAndBaseElevation.xyz,
        frameUniforms.specimenHalfExtentsAndDetailScale.xyz, 0.05);
    capture.combinedSignedDistanceMeters = polynomialSmoothMax(sculptedCenter, centerCutout, 0.025);
    return capture;
}

float evaluatePrismaticColumnTapFromSharedCache(CatalogTurntableFrameUniforms frameUniforms,
                                                ColumnarCoolingFanWarpCache fanWarpCache,
                                                ColumnarCoolingTetrahedronCache cache, float3 centerHitPointMeters,
                                                float3 offsetMeters, float centerElevationMeters,
                                                float2 centerGradientHorizontal, float slopeGradient) {
    const float3 tapPoint = centerHitPointMeters + offsetMeters;
    const float localElevation = centerElevationMeters + dot(centerGradientHorizontal, offsetMeters.xz);
    const float baseSignedDistance = (tapPoint.y - localElevation) * rsqrt(1.0 + slopeGradient * slopeGradient);
    const float sculpted = evaluateColumnarCoolingDistanceFromTetrahedronCache(
        tapPoint, baseSignedDistance, localElevation, slopeGradient, fanWarpCache, offsetMeters,
        centerGradientHorizontal, 1.0, cache);
    const float cutout = evaluateRoundedBoxSignedDistanceMeters(
        tapPoint - frameUniforms.specimenCenterOffsetAndBaseElevation.xyz,
        frameUniforms.specimenHalfExtentsAndDetailScale.xyz, 0.05);
    return polynomialSmoothMax(sculpted, cutout, 0.025);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidth = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    const uint viewportHeight = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    if (threadIdentifier.x >= viewportWidth || threadIdentifier.y >= viewportHeight) {
        return;
    }
    const uint pixelLinearIndex = threadIdentifier.y * viewportWidth + threadIdentifier.x;
    CatalogTurntableGeometrySample sample = geometrySamples[pixelLinearIndex];
    const float4 packedFactors = unpackUnorm8x4Words(asuint(sample.geometricNormalAndLightingFactors.w));
    if (packedFactors.z < 0.25 || packedFactors.z > 0.75) {
        return;
    }

    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight);

    const float coarseDistanceMeters = sample.hitPointAndEyeDistanceMeters.w;
    const float3 coarseHitPointMeters = rayOrigin + rayDirectionUnit * coarseDistanceMeters;
    const float3 coarseNormalRaw = sample.geometricNormalAndLightingFactors.xyz;
    const float3 coarseNormalUnit =
        length(coarseNormalRaw) > 1.0e-5 ? normalize(coarseNormalRaw) : float3(0.0, 1.0, 0.0);

    const ColumnarCoolingFanWarpCache fanWarpCache =
        evaluateColumnarCoolingFanWarpCache(geologicalUniforms.grid, coarseHitPointMeters, geologicalUniforms.recipe);

    // Single local-star capture at the 192^3 hit point + zero-hash local-star Newton snap; re-capture only if the snap
    // stepped more than 0.075 m (crossed a Voronoi boundary or grazed a trilinear corner halo).
    float captureDistanceMeters = coarseDistanceMeters;
    float3 capturePointMeters = coarseHitPointMeters;
    ColumnarStarCaptureResult capture = captureColumnarLocalStarAtPoint(
        frameUniforms, geologicalUniforms, fanWarpCache, coarseHitPointMeters, capturePointMeters);

    float snapOffsetDistanceMeters = 0.0;
    float polishedDistanceValue = capture.combinedSignedDistanceMeters;
    [loop]
    for (uint snapIndex = 0u; snapIndex < 2u; ++snapIndex) {
        if (abs(polishedDistanceValue) <= 0.0025) {
            break;
        }
        snapOffsetDistanceMeters += clamp(polishedDistanceValue * 0.85, -0.24, 0.24);
        polishedDistanceValue = evaluatePrismaticColumnTapFromSharedCache(
            frameUniforms, fanWarpCache, capture.cache, capturePointMeters,
            rayDirectionUnit * snapOffsetDistanceMeters, capture.macroSample.solidBedElevationMeters,
            capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    }

    if (abs(snapOffsetDistanceMeters) > 0.075 || abs(polishedDistanceValue) > 0.020) {
        captureDistanceMeters += clamp(snapOffsetDistanceMeters, -0.55, 0.55);
        capturePointMeters = rayOrigin + rayDirectionUnit * captureDistanceMeters;
        capture = captureColumnarLocalStarAtPoint(
            frameUniforms, geologicalUniforms, fanWarpCache, coarseHitPointMeters, capturePointMeters);
        snapOffsetDistanceMeters = 0.0;
        polishedDistanceValue = capture.combinedSignedDistanceMeters;
        if (abs(polishedDistanceValue) > 0.0025 && abs(polishedDistanceValue) < 0.18) {
            snapOffsetDistanceMeters = clamp(polishedDistanceValue * 0.85, -0.18, 0.18);
            polishedDistanceValue = evaluatePrismaticColumnTapFromSharedCache(
                frameUniforms, fanWarpCache, capture.cache, capturePointMeters,
                rayDirectionUnit * snapOffsetDistanceMeters, capture.macroSample.solidBedElevationMeters,
                capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
        }
    }

    const float resolvedDistanceMeters = captureDistanceMeters + snapOffsetDistanceMeters;
    const float3 polishOffsetMeters = rayDirectionUnit * snapOffsetDistanceMeters;
    const float3 hitPointMeters = capturePointMeters + polishOffsetMeters;

    const float pixelConeRadiusMeters =
        max(resolvedDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0012);
    const float epsilonMeters = clamp(resolvedDistanceMeters * 0.00075, 0.0025, 0.011);
    const float3 axisSign = float3(rayDirectionUnit.x <= 0.0 ? 1.0 : -1.0, rayDirectionUnit.y <= 0.0 ? 1.0 : -1.0,
                                   rayDirectionUnit.z <= 0.0 ? 1.0 : -1.0);
    const float distanceX = evaluatePrismaticColumnTapFromSharedCache(
        frameUniforms, fanWarpCache, capture.cache, capturePointMeters,
        polishOffsetMeters + float3(axisSign.x * epsilonMeters, 0.0, 0.0), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float distanceY = evaluatePrismaticColumnTapFromSharedCache(
        frameUniforms, fanWarpCache, capture.cache, capturePointMeters,
        polishOffsetMeters + float3(0.0, axisSign.y * epsilonMeters, 0.0), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float distanceZ = evaluatePrismaticColumnTapFromSharedCache(
        frameUniforms, fanWarpCache, capture.cache, capturePointMeters,
        polishOffsetMeters + float3(0.0, 0.0, axisSign.z * epsilonMeters), capture.macroSample.solidBedElevationMeters,
        capture.macroSample.terrainGradientHorizontal, capture.slopeGradient);
    const float3 rawGradient = (float3(distanceX, distanceY, distanceZ) - float3(polishedDistanceValue)) * axisSign;
    float3 normalUnit = coarseNormalUnit;
    const float gradientLength = length(rawGradient);
    if (gradientLength > 1.0e-5) {
        const float3 analyticalNormalUnit = rawGradient / gradientLength;
        if (dot(analyticalNormalUnit, -rayDirectionUnit) > -0.10) {
            normalUnit = analyticalNormalUnit;
        }
    }
    const float normalDotView = dot(normalUnit, -rayDirectionUnit);
    if (normalDotView < 0.04) {
        normalUnit = normalize(normalUnit - rayDirectionUnit * (0.04 - normalDotView));
    }

    const uint matterClass = (geologicalUniforms.columnContext.packedMetadata >> 20u) & 0xFu;
    const float wetness = saturate(frameUniforms.sunIrradianceOverPiAndWetness.w);
    const float3 baseLinearAlbedo = geologicalUniforms.columnContext.fallbackOptics.xyz;
    const float baseRoughness = geologicalUniforms.columnContext.fallbackOptics.w;
    const float creviceShade = lerp(1.0, 0.80, saturate(capture.jointCreviceProximity * 0.82));
    const float3 mineralTintRgb = lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93),
                                       saturate(0.5 + 0.5 * capture.blockMineralTintBias));
    const float3 resolvedAlbedo = clamp(
        baseLinearAlbedo * creviceShade * mineralTintRgb * clamp(capture.blockAlbedoModulation, 0.72, 1.48),
        float3(0.008), float3(0.95));
    const float resolvedRoughness =
        clamp(lerp(baseRoughness + 0.04, baseRoughness - 0.07, saturate(capture.exposedColumnMask)), 0.16, 0.96);
    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(normalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters = clamp(safeConeRadius / max(length(normalUnit.xz), 0.18), 1.0e-3, 64.0);
    const float bakedOcclusion = clamp(1.0 - 0.22 * capture.jointCreviceProximity, 0.74, 1.0);
    const uint packedMatterClasses = (matterClass & 0xFu) | ((matterClass & 0xFu) << 4u);

    ResolvedSurfaceSample surfaceSample;
    surfaceSample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(normalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(resolvedAlbedo, bakedOcclusion),
        packUnorm8x4Words(float4(resolvedRoughness, wetness, 0.42, 0.0)),
        packResolvedSampleTemperatureAndChannel(288.15, capture.jointCreviceProximity, false,
                                                visibilityChannelSparseSignedDistanceField));
    surfaceSample.word1 = uint4(packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
                                packHalf2Words(float2(0.0, 0.0)), packedMatterClasses,
                                packSignedVectorAndUnorm8(float3(0.0, 1.0, 0.0), 1.25, 0.0));

    const float refinedAmbientOcclusion = saturate(packedFactors.y * lerp(1.0, 0.70, capture.jointCreviceProximity));
    sample.surfaceSample = surfaceSample;
    sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, resolvedDistanceMeters);
    sample.geometricNormalAndLightingFactors = float4(
        normalUnit, asfloat(packUnorm8x4Words(float4(packedFactors.x, refinedAmbientOcclusion, packedFactors.z, 0.0))));
    geometrySamples[pixelLinearIndex] = sample;
}
