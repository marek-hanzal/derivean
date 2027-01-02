// Band A (0..142 m) Unified GPU Sparse 3D SDF Compute Resolve Pass 2 for Unified Visibility Buffer Channel 6:
// clears non-Channel-6 tags (for Channel 7 3D Surfels) and resolves Band A pixels via fast 4-tap hardware trilinear
// brick-atlas normals + single-point optics.
#include "planet-surface/SurfaceThermalCycleOptics.slang"
#include "sparse-sdf/EvaluateSurfaceAnchorSlotSdf.slang"
#include "sparse-sdf/EvaluateVolumetricGeochemicalVeins.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "sparse-sdf/VolumeStackCornerHorizonBlend.slang"
#include "sparse-sdf/VolumeStackDistantBedrockRelief.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture2D<uint2> visibilityPayloadTexture : register(t1, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t2, space0);
ByteAddressBuffer columnContextClipmap : register(t3, space0);
ByteAddressBuffer stackRecipes : register(t4, space0);
ByteAddressBuffer stratigraphyRecords : register(t5, space0);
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
Sampler3D sparseSdfBrickAtlas;
Texture2D<uint2> visibilityPayloadTexture;
Texture3D<uint> sparseSdfIndirectionClipmap;
#endif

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
    const uint hitRingIndex = dispatch.payload.x & sparseSdfPayloadRingMask;
    const bool hitUsedHeightfieldFallback = (dispatch.payload.x & sparseSdfPayloadHeightfieldFallbackFlag) != 0u;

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
    float pixelConeRadiusMeters = 1.0e-3;
    ColumnContextMetadataCorners metadataCorners;
    GpuGeologicalStackRecipe recipe;
    uint stratigraphyIndex = 0u;
    const GpuColumnContextCell columnContext = resolveVisibilityColumnContextAndConeRadius(
        gridUniforms, columnContextClipmap, stackRecipes, rayFrame, eyeDistanceMeters, hitChartPointMeters.xz,
        pixelConeRadiusMeters, metadataCorners, recipe, stratigraphyIndex);

    const float hitBandACarvingEnvelope = computeBandACarvingEnvelope(gridUniforms, hitChartPointMeters);
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const bool usePureHeightfieldNormal = hitUsedHeightfieldFallback || stackWeight <= 1.0e-3;
    const bool needsSharedMacroNormal = usePureHeightfieldNormal || hitBandACarvingEnvelope < 0.999;
    float3 sharedMacroNormalUnit = float3(0.0, 1.0, 0.0);
    float sharedMacroCurvature = 0.0;
    if (needsSharedMacroNormal) {
        const float macroNormalStepMeters = computeSharedMacroTerrainNormalStepMeters(
            gridUniforms, hitChartPointMeters.xz, pixelConeRadiusMeters);
        sampleSharedMacroTerrainNormalAndCurvatureChart(
            gridUniforms, columnContextClipmap, hitChartPointMeters.xz, columnContext.elevationAndWater.x,
            macroNormalStepMeters, sharedMacroNormalUnit, sharedMacroCurvature);
    }
    float3 hitChartNormalUnit = sharedMacroNormalUnit;
    float analyticalScaledCurvature = sharedMacroCurvature;
    if (!usePureHeightfieldNormal) {
        hitChartNormalUnit = evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters, hitRingIndex,
            pixelConeRadiusMeters, sharedMacroNormalUnit, sharedMacroCurvature, hitBandACarvingEnvelope,
            analyticalScaledCurvature);
    }

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float baseSignedDistanceMeters =
        (hitChartPointMeters.y - solidBedElevationMeters) * rsqrt(1.0 + slopeGradient * slopeGradient);

    const bool erosionPotentiallyActive =
        saturate(recipe.pass4ColumnarCooling.x) < 0.55 && slopeGradient > 0.24 &&
        (recipe.pass2And3Carving.z > 1.0e-3 || recipe.pass2And3Carving.w > 1.0e-3 ||
         recipe.pass3ArchAndPrecipitate.z > 1.0e-3 || recipe.pass3OverhangAndArch.z > 0.5);
    const float distantReliefWeight = saturate(1.0 - hitBandACarvingEnvelope);
    const uint horizonCount = loadStratigraphyHorizonCount(stratigraphyRecords, stratigraphyIndex);
    // Single-horizon un-carved crystalline bedrock has zero fine stratigraphic bedding transitions -> Nyquist-gate
    // sub-meter micro/meso domain warp noises cleanly without altering lighting gradients or sedimentary strata!
    const float warpFilterWidthMeters =
        (distantReliefWeight <= 1.0e-3 && !erosionPotentiallyActive && horizonCount <= 1u &&
         recipe.pass2Horizons.w <= 0.05)
            ? max(pixelConeRadiusMeters, 3.0)
            : pixelConeRadiusMeters;

    const bool hasHorizontalStructuralWarp =
        distantReliefWeight > 1.0e-3 || erosionPotentiallyActive || abs(recipe.pass1TiltAndFold.x) > 1.0e-4 ||
        abs(recipe.pass1TiltAndFold.z) > 1.0e-4 || abs(recipe.pass1FaultAndStrain.w) > 1.0e-3 ||
        (recipe.pass3ArchAndPrecipitate.w >= 0.5 && recipe.pass4FracturePrimary.w > 1.0e-4);
    const bool hasCoupledMultiHorizonWarp =
        saturate(recipe.pass1Anisotropy.y) > 1.0e-4 && (horizonCount > 1u || recipe.pass2Horizons.w > 0.05);
    const bool needsHorizontalWarp = hasHorizontalStructuralWarp || hasCoupledMultiHorizonWarp;
    const StratigraphicWarpSample centerWarpSample =
        needsHorizontalWarp
            ? evaluateStratigraphicWarp3D(gridUniforms, hitChartPointMeters, columnContext, recipe,
                                          warpFilterWidthMeters)
            : evaluateStratigraphicWarpVerticalOnly3D(gridUniforms, hitChartPointMeters, columnContext, recipe,
                                                      warpFilterWidthMeters);
    StratigraphicHorizonSample centerHorizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        centerWarpSample.stratigraphicDepthBelowReferenceMeters, pixelConeRadiusMeters, true);
    centerHorizonSample = blendStratigraphicHorizonSampleAcrossMetadataCorners(
        stratigraphyRecords, columnContext, recipe, centerWarpSample.stratigraphicDepthBelowReferenceMeters,
        pixelConeRadiusMeters, metadataCorners, centerHorizonSample);

    DifferentialErosionResult erosionResult;
    erosionResult.signedDistanceMeters = baseSignedDistanceMeters;
    erosionResult.undercutRecessWeight = 0.0;
    erosionResult.ledgeProtrusionWeight = 0.0;
    erosionResult.archWallWeight = 0.0;
    if (erosionPotentiallyActive) {
        const float4 terraceStepProfile = sampleHorizontalTerraceStepProfile(
            gridUniforms, columnContextClipmap, hitChartPointMeters.xz, recipe.pass3ArchAndPrecipitate.z);
        erosionResult = evaluateDifferentialErosion3D(
            gridUniforms, hitChartPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerWarpSample,
            centerHorizonSample, hitBandACarvingEnvelope, terraceStepProfile);
    }
    const SurfaceAnchorSlotSdfResult anchorSlotResult = evaluateSurfaceAnchorSlotSdf3D(
        gridUniforms, hitChartPointMeters, erosionResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext,
        recipe, centerWarpSample, centerHorizonSample, hitBandACarvingEnvelope);
    erosionResult.signedDistanceMeters = anchorSlotResult.signedDistanceMeters;
    erosionResult.undercutRecessWeight =
        max(erosionResult.undercutRecessWeight,
            max(anchorSlotResult.overhangAlcoveWeight, anchorSlotResult.dissolutionCavityWeight));
    erosionResult.archWallWeight = max(erosionResult.archWallWeight, anchorSlotResult.naturalArchWeight);

    FractureBreakupResult fractureResult = evaluateFastDistantFractureOptics(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, baseSignedDistanceMeters,
        erosionResult.signedDistanceMeters, columnContext, recipe, centerWarpSample, centerHorizonSample,
        hitBandACarvingEnvelope);

    if (distantReliefWeight > 1.0e-3 && surfaceUniforms.regionalGeometry.w == 0u) {
        applyDistantBedrockRelief3D(
            gridUniforms, hitChartPointMeters, pixelConeRadiusMeters, columnContext, recipe, centerWarpSample,
            centerHorizonSample, distantReliefWeight, hitChartNormalUnit, analyticalScaledCurvature, fractureResult,
            erosionResult.undercutRecessWeight);
    }

    const float continuousWaterFlagWeight =
        evaluateBilinearColumnFlagWeight(metadataCorners, sparseSdfColumnFlagHasWater);
    const GpuColumnContextCell seasonalColumnContext =
        applyDayTimeSeasonalTemperatureToColumnContext(columnContext, surfaceUniforms);
    SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        gridUniforms, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters,
        seasonalColumnContext, recipe, centerHorizonSample, erosionResult, fractureResult, hitBandACarvingEnvelope, true,
        float4(-1.0, 0.0, 0.0, 0.0), hitChartNormalUnit, continuousWaterFlagWeight);
    float overheadPrecipitationExposureFraction = 1.0;
    if (surfaceUniforms.surfaceThermalCycleCryosphere.w > 0.5 && !usePureHeightfieldNormal) {
        SparseSdfIndirectionCache shelterCache = makeEmptySparseSdfIndirectionCache();
        const float3 lowProbePoint = hitChartPointMeters + float3(0.0, 1.6, 0.0);
        const float3 highProbePoint = hitChartPointMeters + float3(0.0, 4.2, 0.0);
        const SparseSdfRingQuery lowShelterQuery = sampleSparseSdfBrickPoolFastNoBorderBlend(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, lowProbePoint,
            max(resolveFirstCandidateSparseSdfRing(gridUniforms, lowProbePoint), 1u), shelterCache);
        const SparseSdfRingQuery highShelterQuery = sampleSparseSdfBrickPoolFastNoBorderBlend(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, highProbePoint,
            max(resolveFirstCandidateSparseSdfRing(gridUniforms, highProbePoint), 2u), shelterCache);
        const bool lowBlocked = lowShelterQuery.valid &&
                                lowShelterQuery.slotIndex != sparseSdfBrickEmptyAirSentinel &&
                                lowShelterQuery.slotIndex != sparseSdfBrickUnbakedHeightfieldSentinel &&
                                lowShelterQuery.signedDistanceMeters < 0.08;
        const bool highBlocked = highShelterQuery.valid &&
                                 highShelterQuery.slotIndex != sparseSdfBrickEmptyAirSentinel &&
                                 highShelterQuery.slotIndex != sparseSdfBrickUnbakedHeightfieldSentinel &&
                                 highShelterQuery.signedDistanceMeters < 0.12;
        if (lowBlocked || highBlocked) {
            overheadPrecipitationExposureFraction = lowBlocked ? 0.0 : 0.18;
        }
    }
    const float liveSurfaceTemperatureKelvin = applyDayTimeThermalCycleToSurficialMantle(
        gridUniforms, surfaceUniforms, hitChartPointMeters, hitChartNormalUnit, columnContext,
        overheadPrecipitationExposureFraction, mantleResult);
    applyVolumetricGeochemicalVeinsAndFissures3D(
        gridUniforms, hitChartPointMeters, centerWarpSample.stratigraphicDepthBelowReferenceMeters, columnContext,
        centerHorizonSample, hitChartNormalUnit, pixelConeRadiusMeters, anchorSlotResult.naturalRestWeight,
        hitBandACarvingEnvelope, fractureResult.fractureProximity, mantleResult);

    resolvedSurfaceBuffer[pixelLinearIndex] = packResolvedVolumeStackSurfaceSample(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters,
        analyticalScaledCurvature, columnContext, centerWarpSample, centerHorizonSample, erosionResult, fractureResult,
        mantleResult, visibilityChannelSparseSignedDistanceField, continuousWaterFlagWeight,
        liveSurfaceTemperatureKelvin);
}
