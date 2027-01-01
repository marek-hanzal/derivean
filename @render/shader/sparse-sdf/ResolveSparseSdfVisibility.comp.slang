// Band A (0..142 m) Unified GPU Sparse 3D SDF Compute Resolve Pass 2 for Unified Visibility Buffer Channel 6:
// clears non-Channel-6 tags (for Channel 7 3D Surfels), consumes Pass 1c precomputed sharp chart normal + Pass 4b
// optical scalars on close-range sharp features (or verified smooth close turf), and resolves all other Band A pixels
// via fast 4-tap hardware trilinear brick-atlas normals + single-point optics.
#include "sparse-sdf/EvaluateSurfaceAnchorSlotSdf.slang"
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

    uint precomputedSharpTag = 0u;
    uint4 precomputedSharpWord0 = uint4(0u, 0u, 0u, 0u);
    if ((dispatch.payload.x & sparseSdfPayloadSharpAnalyticalFlag) != 0u) {
        precomputedSharpWord0 = resolvedSurfaceBuffer[pixelLinearIndex].word0;
        precomputedSharpTag = precomputedSharpWord0.w;
    }
    const bool hasPrecomputedSharp = (precomputedSharpTag == sparseSdfSharpPrecomputeValidTag);
    const bool verifiedSmoothCloseTurf = (precomputedSharpTag == sparseSdfSharpPrecomputeSmoothTurfTag);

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
    float3 hitChartNormalUnit = float3(0.0, 1.0, 0.0);
    float analyticalScaledCurvature = 0.0;
    if (hasPrecomputedSharp) {
        hitChartNormalUnit = unpackOctahedralUnitNormalSnorm16(precomputedSharpWord0.x);
        const float4 unpackedSharpOpticsPreview = unpackUnorm8x4Words(precomputedSharpWord0.y);
        analyticalScaledCurvature =
            clamp(0.28 * unpackedSharpOpticsPreview.y * (1.0 - unpackedSharpOpticsPreview.x) -
                      0.55 * unpackedSharpOpticsPreview.x,
                  -1.2, 1.2);
    } else {
        // Inside 100 m (carvingEnvelope >= 0.999) on sculpted brick hits, macro terrain normal is dead -> skip loads!
        // Across the 100..142 m Band A <-> Band B handoff, sample the exact symmetric 2.0 m macro normal & curvature
        // shared identically by Band B Ring 0 meshlets so the 135 m cutout has zero normal or lighting step.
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
        if (usePureHeightfieldNormal) {
            hitChartNormalUnit = sharedMacroNormalUnit;
            analyticalScaledCurvature = sharedMacroCurvature;
        } else {
            hitChartNormalUnit = evaluateSparseSdfBrickAtlasNormalAndCurvatureChart(
                gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, hitChartPointMeters, hitRingIndex,
                pixelConeRadiusMeters, sharedMacroNormalUnit, sharedMacroCurvature, hitBandACarvingEnvelope,
                analyticalScaledCurvature);
        }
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
        (!hasPrecomputedSharp && !verifiedSmoothCloseTurf && recipe.pass3ArchAndPrecipitate.w >= 0.5 &&
         recipe.pass4FracturePrimary.w > 1.0e-4);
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

    FractureBreakupResult fractureResult;
    if (hasPrecomputedSharp) {
        const float4 unpackedSharpOptics = unpackUnorm8x4Words(precomputedSharpWord0.y);
        fractureResult.signedDistanceMeters = asfloat(precomputedSharpWord0.z);
        fractureResult.fractureProximity =
            max(unpackedSharpOptics.x, centerWarpSample.faultProximity * hitBandACarvingEnvelope);
        fractureResult.exposedBlockRockMask = unpackedSharpOptics.y;
        fractureResult.blockAlbedoModulation = 0.5 + unpackedSharpOptics.z * 1.5;
        fractureResult.blockMineralTintBias = unpackedSharpOptics.w * 2.0 - 1.0;
    } else if (verifiedSmoothCloseTurf) {
        fractureResult.signedDistanceMeters = erosionResult.signedDistanceMeters;
        fractureResult.fractureProximity = centerWarpSample.faultProximity * hitBandACarvingEnvelope;
        fractureResult.exposedBlockRockMask = 0.0;
        fractureResult.blockAlbedoModulation = 1.0;
        fractureResult.blockMineralTintBias = 0.0;
    } else {
        fractureResult = evaluateFastDistantFractureOptics(
            gridUniforms, hitChartPointMeters, hitChartNormalUnit, baseSignedDistanceMeters,
            erosionResult.signedDistanceMeters, columnContext, recipe, centerWarpSample, centerHorizonSample,
            hitBandACarvingEnvelope);
    }

    if (!hasPrecomputedSharp && distantReliefWeight > 1.0e-3 && surfaceUniforms.regionalGeometry.w == 0u) {
        applyDistantBedrockRelief3D(
            gridUniforms, hitChartPointMeters, pixelConeRadiusMeters, columnContext, recipe, centerWarpSample,
            centerHorizonSample, distantReliefWeight, hitChartNormalUnit, analyticalScaledCurvature, fractureResult,
            erosionResult.undercutRecessWeight);
    }

    const float continuousWaterFlagWeight =
        evaluateBilinearColumnFlagWeight(metadataCorners, sparseSdfColumnFlagHasWater);
    SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        gridUniforms, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext,
        recipe, centerHorizonSample, erosionResult, fractureResult, hitBandACarvingEnvelope, true,
        float4(-1.0, 0.0, 0.0, 0.0), hitChartNormalUnit, continuousWaterFlagWeight);
    const float microFissureNyquist = (1.0 - smoothstep(0.10, 0.42, pixelConeRadiusMeters)) * hitBandACarvingEnvelope;
    const float microFissureAnchorWeight =
        microFissureNyquist > 1.0e-3
            ? evaluateMicroFissureVeinAnchorWeight(gridUniforms, hitChartPointMeters, hitChartNormalUnit,
                                                   centerHorizonSample.hardness, fractureResult.fractureProximity,
                                                   anchorSlotResult.naturalRestWeight) *
                  microFissureNyquist
            : 0.0;
    const float exposedRockFissureMask =
        microFissureAnchorWeight * (1.0 - saturate(mantleResult.snowIceCover)) *
        (1.0 - smoothstep(0.12, 0.45, columnContext.surficialThicknesses.z));
    if (exposedRockFissureMask > 1.0e-3) {
        fractureResult.fractureProximity = max(fractureResult.fractureProximity, exposedRockFissureMask * 0.55);
        mantleResult.linearAlbedoRgb *= lerp(float3(1.0, 1.0, 1.0), float3(0.88, 0.89, 0.91), exposedRockFissureMask * 0.45);
        mantleResult.roughness = lerp(mantleResult.roughness, max(mantleResult.roughness - 0.08, 0.24),
                                      exposedRockFissureMask * 0.42);
    }

    resolvedSurfaceBuffer[pixelLinearIndex] = packResolvedVolumeStackSurfaceSample(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters,
        analyticalScaledCurvature, columnContext, centerWarpSample, centerHorizonSample, erosionResult, fractureResult,
        mantleResult, visibilityChannelSparseSignedDistanceField, continuousWaterFlagWeight);
}
