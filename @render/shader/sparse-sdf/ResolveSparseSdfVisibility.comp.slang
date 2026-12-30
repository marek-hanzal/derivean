// Band A (0..150 m) GPU Sparse 3D SDF Compute Resolve Pass 2 for #614 Unified Visibility Buffer Channel 6:
// runs strictly on Channel 6 hit pixels (sky & Band B/C exit on instruction 1 clearing resolvedSurfaceBuffer channel
// tag for Channel 7 3D Surfels), reusing Pass 1's analytical domain-warp Jacobian, Pass 2's cached center horizon
// bracket, Pass 3/5 slow modulators, and Pass 4 precomputed world joint planes across all 4 tetrahedron normal taps.
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer stackRecipes : register(t2, space0);
ByteAddressBuffer stratigraphyRecords : register(t3, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

GpuColumnContextCell withLocalResolveElevationAndSlope(GpuColumnContextCell baseContext, float2 elevationAndSlope) {
    GpuColumnContextCell localizedContext = baseContext;
    localizedContext.elevationAndWater.x = elevationAndSlope.x;
    localizedContext.elevationAndWater.w = elevationAndSlope.y;
    return localizedContext;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    const bool matchedSparseSdfChannel = tryResolveVisibilityChannelPixel(
        threadIdentifier, cameraFrame, visibilityPayloadTexture, visibilityChannelSparseSignedDistanceField, dispatch);
    if (!dispatch.inBounds) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u || !matchedSparseSdfChannel) {
        // Clear pre-resolved channel tag so Channel 7 3D Surfels never blend with stale memory on non-SDF pixels.
        resolvedSurfaceBuffer[pixelLinearIndex].word0.w = 0u;
        return;
    }

    const uint2 pixelCoordinate = dispatch.pixelCoordinate;
    const float rayDistanceMeters = asfloat(dispatch.payload.y);
    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, rayOriginChartMeters,
                                           rayDirectionChartUnit);

    const float3 hitChartPointMeters = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
    float3 hitOutwardUnit;
    const float3 hitEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, hitChartPointMeters.xz, hitChartPointMeters.y, hitOutwardUnit);

    const float eyeDistanceMeters = max(length(hitEyeRelativeMeters), 1.0e-4);
    const float raySpreadPerMeter =
        max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY)) / max(length(rayFrame.centerRay), 1.0e-5);
    const float pixelConeRadiusMeters = max(eyeDistanceMeters * raySpreadPerMeter, 1.0e-3);

    const GpuColumnContextCell columnContext =
        sampleColumnContextCell(gridUniforms, columnContextClipmap, hitChartPointMeters.xz);
    const uint packedMetadata = columnContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;

    const float hitBandACarvingEnvelope = computeBandACarvingEnvelope(gridUniforms, hitChartPointMeters);
    StratigraphicHorizonSample centerHorizonSample;
    const VolumeStackTetrahedronCache centerCache = prepareVolumeStackTetrahedronCache(
        gridUniforms, hitChartPointMeters, columnContext, recipe, stratigraphyRecords, stratigraphyIndex,
        pixelConeRadiusMeters, hitBandACarvingEnvelope, centerHorizonSample);

    const float gradientStepMeters = clamp(max(pixelConeRadiusMeters * 1.15, 0.04), 0.04, 0.45);
    const float3 tetraOffsetZero = float3(1.0, -1.0, -1.0);
    const float3 tetraOffsetOne = float3(-1.0, -1.0, 1.0);
    const float3 tetraOffsetTwo = float3(-1.0, 1.0, -1.0);
    const float3 tetraOffsetThree = float3(1.0, 1.0, 1.0);
    const float3 offsetZero = tetraOffsetZero * gradientStepMeters;
    const float3 offsetOne = tetraOffsetOne * gradientStepMeters;
    const float3 offsetTwo = tetraOffsetTwo * gradientStepMeters;
    const float3 offsetThree = tetraOffsetThree * gradientStepMeters;
    const float3 samplePointZero = hitChartPointMeters + offsetZero;
    const float3 samplePointOne = hitChartPointMeters + offsetOne;
    const float3 samplePointTwo = hitChartPointMeters + offsetTwo;
    const float3 samplePointThree = hitChartPointMeters + offsetThree;

    const float sampleDistanceZero = evaluateVolumeStackSignedDistanceFromCenterCache(
        gridUniforms, samplePointZero, offsetZero, centerCache,
        withLocalResolveElevationAndSlope(
            columnContext, sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, samplePointZero.xz)),
        recipe, stratigraphyRecords, stratigraphyIndex, pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceOne = evaluateVolumeStackSignedDistanceFromCenterCache(
        gridUniforms, samplePointOne, offsetOne, centerCache,
        withLocalResolveElevationAndSlope(
            columnContext, sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, samplePointOne.xz)),
        recipe, stratigraphyRecords, stratigraphyIndex, pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceTwo = evaluateVolumeStackSignedDistanceFromCenterCache(
        gridUniforms, samplePointTwo, offsetTwo, centerCache,
        withLocalResolveElevationAndSlope(
            columnContext, sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, samplePointTwo.xz)),
        recipe, stratigraphyRecords, stratigraphyIndex, pixelConeRadiusMeters, hitBandACarvingEnvelope);
    const float sampleDistanceThree = evaluateVolumeStackSignedDistanceFromCenterCache(
        gridUniforms, samplePointThree, offsetThree, centerCache,
        withLocalResolveElevationAndSlope(
            columnContext, sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, samplePointThree.xz)),
        recipe, stratigraphyRecords, stratigraphyIndex, pixelConeRadiusMeters, hitBandACarvingEnvelope);

    const float3 rawNormalChart = tetraOffsetZero * sampleDistanceZero + tetraOffsetOne * sampleDistanceOne +
                                  tetraOffsetTwo * sampleDistanceTwo + tetraOffsetThree * sampleDistanceThree;
    const float normalLength = length(rawNormalChart);
    const float3 hitChartNormalUnit = normalLength > 1.0e-5 ? (rawNormalChart / normalLength) : float3(0.0, 1.0, 0.0);

    float centerDistanceMeters = 0.0;
    ResolvedSurfaceSample resolvedSample = evaluateVolumeStackSurfaceSampleFromCenterCache(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters, 0.0,
        columnContext, recipe, centerCache, centerHorizonSample, hitBandACarvingEnvelope, centerDistanceMeters,
        visibilityChannelSparseSignedDistanceField);

    const float overhangEnvelope = max(recipe.pass3OverhangAndArch.x, 12.0) + max(recipe.pass4And5Talus.w, 0.0) +
                                   max(recipe.pass5Cryosphere.y, 0.0) + 6.0;
    const float stencilCenterDistance =
        (hitBandACarvingEnvelope < 0.9999 ||
         abs(hitChartPointMeters.y - columnContext.elevationAndWater.x) > overhangEnvelope)
            ? evaluateVolumeStackSignedDistanceFromCenterCache(
                  gridUniforms, hitChartPointMeters, float3(0.0, 0.0, 0.0), centerCache, columnContext, recipe,
                  stratigraphyRecords, stratigraphyIndex, pixelConeRadiusMeters, hitBandACarvingEnvelope)
            : centerDistanceMeters;
    const float sdfLaplacian =
        (0.25 * (sampleDistanceZero + sampleDistanceOne + sampleDistanceTwo + sampleDistanceThree) -
         stencilCenterDistance) /
        max(gradientStepMeters * gradientStepMeters, 1.0e-4);
    const float analyticalScaledCurvature = clamp(-sdfLaplacian * 0.45, -1.5, 1.5);
    const float2 stratigraphicOffsetAndUnused = unpackHalf2Words(resolvedSample.word1.y);
    resolvedSample.word1.y = packHalf2Words(float2(stratigraphicOffsetAndUnused.x, analyticalScaledCurvature));

    resolvedSurfaceBuffer[pixelLinearIndex] = resolvedSample;
}
