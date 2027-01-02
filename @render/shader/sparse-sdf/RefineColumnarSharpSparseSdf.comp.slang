// Band A Pass 1c-A: Dedicated Zero-Spill Indirect Prismatic Column Sharp Refiner (< 28 m).
// Uses slim field-by-field clipmap loading + analytical bilinear terrainGradientXZ (0 extra loads), precomputed
// zero-hash collapsed-segment descriptors, and 3-tap camera-facing forward-difference normal + 1-step planar Newton.
#include "sparse-sdf/SparseSdfSharpRefineCommon.slang"
#include "sparse-sdf/VolumeStackColumnarFastCache.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer sharpTileRecordsBuffer : register(t2, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u2, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<SparseSdfSharpTileRecord> sharpTileRecordsBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

float evaluateColumnarTapDistanceMeters(float3 offsetMeters, float3 centerHitPointMeters, float solidElevationMeters,
                                        float2 terrainGradientXZ, float inverseSlopeMagnitude, float slopeGradient,
                                        float fluidMask, float activeColumnarWeight,
                                        ColumnarCoolingFanWarpCache fanWarpCache,
                                        ColumnarCoolingTetrahedronCache columnarTetrahedronCache,
                                        CachedCollapsedSegmentDescriptor primarySegment,
                                        CachedCollapsedSegmentDescriptor secondarySegment,
                                        float segmentSinkOffsetMeters, SharpMantleScalarTerms mantleTerms,
                                        float stackWeight, float carvingEnvelope) {
    const float3 tapPoint = centerHitPointMeters + offsetMeters;
    const float deltaGroundMeters = dot(terrainGradientXZ, offsetMeters.xz);
    const float localElevation = solidElevationMeters + deltaGroundMeters;
    const float tapBaseSignedDistanceMeters = (tapPoint.y - localElevation) * inverseSlopeMagnitude;
    float tapSculpted = evaluateColumnarCoolingDistanceFromTetrahedronCache(
        tapPoint, tapBaseSignedDistanceMeters, localElevation, slopeGradient, fanWarpCache, offsetMeters,
        terrainGradientXZ, activeColumnarWeight, columnarTetrahedronCache);
    if (primarySegment.active) {
        const float3 tapDeltaRelativeToGround =
            float3(offsetMeters.x, offsetMeters.y - deltaGroundMeters, offsetMeters.z);
        float segmentDistance = evaluateCachedCollapsedSegmentDescriptorMeters(primarySegment, tapDeltaRelativeToGround);
        if (secondarySegment.active) {
            segmentDistance = min(
                segmentDistance, evaluateCachedCollapsedSegmentDescriptorMeters(secondarySegment, tapDeltaRelativeToGround));
        }
        const float tapSegmentApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
            tapPoint.y - localElevation, slopeGradient, fluidMask, 0.24, 0.045);
        tapSculpted =
            polynomialSmoothMin(tapSculpted, segmentDistance + segmentSinkOffsetMeters, tapSegmentApronRadiusMeters);
    }
    return applySharpScalarMantleMeters(tapSculpted, tapBaseSignedDistanceMeters, mantleTerms, stackWeight,
                                        carvingEnvelope);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint sharpTileCapacityPerKind = gridUniforms.clipmapDimensionsAndCounts.z;
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u || groupIdentifier.x >= sharpTileCapacityPerKind) {
        return;
    }
    SharpTilePixelContext pixel;
    if (!tryDecodeSharpTilePixel(groupIdentifier.x, groupThreadIdentifier.xy, sharpTileRecordsBuffer,
                                 visibilityDepthBuffer, resolvedSurfaceBuffer, cameraFrame, surfaceUniforms, pixel)) {
        return;
    }

    float2 terrainGradientXZ = float2(0.0, 0.0);
    const GpuColumnContextCell columnContext = sampleSlimColumnGeometryContextAndGradient(
        gridUniforms, columnContextClipmap, pixel.coarseHitPointMeters.xz, terrainGradientXZ);
    const GpuGeologicalStackRecipe recipe =
        loadGeologicalStackRecipeFromBuffer(stackRecipes, columnContext.packedMetadata & 0x3FFu);
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, pixel.coarseHitPointMeters);

    const float solidElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float dryActiveWeight = stackWeight * carvingEnvelope * (1.0 - saturate(columnContext.macroCoupling.x));
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    const float activeColumnarWeight = columnarWeight * dryActiveWeight * smoothstep(0.06, 0.24, slopeGradient);
    const float baseSignedDistanceMeters = (pixel.coarseHitPointMeters.y - solidElevationMeters) * inverseSlopeMagnitude;
    const uint planetSeed =
        uint(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(gridUniforms.anchorWorldFractionAndSeedHigh.w);

    const ColumnarCoolingFanWarpCache fanWarpCache =
        evaluateColumnarCoolingFanWarpCache(gridUniforms, pixel.coarseHitPointMeters, recipe);
    ColumnarCoolingTetrahedronCache columnarTetrahedronCache;
    float creviceProximity = 0.0;
    float exposedBlockRockMask = 0.0;
    float blockAlbedoModulation = 1.0;
    float blockMineralTintBias = 0.0;
    float pass4BSignedDistanceMeters = captureColumnarCoolingTetrahedronCache(
        gridUniforms, pixel.coarseHitPointMeters, baseSignedDistanceMeters, columnContext, recipe, fanWarpCache,
        terrainGradientXZ, activeColumnarWeight, columnarTetrahedronCache, creviceProximity, exposedBlockRockMask,
        blockAlbedoModulation, blockMineralTintBias);

    const float debrisCover = saturate(columnContext.macroCoupling.y);
    const float talusFootGate =
        max(smoothstep(0.04, 0.16, slopeGradient) * (1.0 - smoothstep(0.48, 0.78, slopeGradient)), 0.50 * debrisCover);
    const float collapsedSegmentGate = smoothstep(0.15, 0.65, columnarWeight) * talusFootGate * dryActiveWeight;
    const float columnarRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cosineSlope = rsqrt(1.0 + min(slopeGradient, 2.0) * min(slopeGradient, 2.0));
    const float segmentSinkOffsetMeters = (1.0 - smoothstep(0.02, 0.35, collapsedSegmentGate)) * 3.5;

    CachedCollapsedSegmentDescriptor primarySegment = (CachedCollapsedSegmentDescriptor)0;
    CachedCollapsedSegmentDescriptor secondarySegment = (CachedCollapsedSegmentDescriptor)0;
    if (collapsedSegmentGate > 1.0e-3 && (slopeGradient < 0.76 || debrisCover > 0.05) &&
        abs(pass4BSignedDistanceMeters) < 5.0) {
        const float heightAboveGround = pixel.coarseHitPointMeters.y - solidElevationMeters;
        float segmentDistance = 1.0e5;
        const SurfaceCellPair2D segmentCells = captureSurfaceHexagonalFieldTierWithDistance2D(
            2u, gridUniforms, pixel.coarseHitPointMeters.xz + float2(1.7, -2.3), 3.4, heightAboveGround, cosineSlope,
            0.28, columnarRadiusMeters, 0.30, 0.014, planetSeed ^ 0x53454700u, segmentDistance);
        if (segmentCells.activeCellCount > 0u) {
            const float2 segmentPlaneUnits = computeWorldLockedCoolingPlaneUnits(
                gridUniforms, pixel.coarseHitPointMeters.xz + float2(1.7, -2.3), 3.4);
            primarySegment = buildCachedCollapsedSegmentDescriptor(
                segmentCells.primaryCellCoordinate, segmentPlaneUnits, 3.4, heightAboveGround, cosineSlope,
                columnarRadiusMeters, planetSeed ^ 0x53454700u);
            if (segmentCells.activeCellCount >= 2u) {
                secondarySegment = buildCachedCollapsedSegmentDescriptor(
                    segmentCells.secondaryCellCoordinate, segmentPlaneUnits, 3.4, heightAboveGround, cosineSlope,
                    columnarRadiusMeters, planetSeed ^ 0x53454700u);
            }
            const float centerSegmentApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
                heightAboveGround, slopeGradient, saturate(columnContext.macroCoupling.x), 0.24, 0.045);
            const float unioned = polynomialSmoothMin(
                pass4BSignedDistanceMeters, segmentDistance + segmentSinkOffsetMeters, centerSegmentApronRadiusMeters);
            const float segmentDominance = smoothstep(0.01, 0.08, pass4BSignedDistanceMeters - unioned);
            exposedBlockRockMask = max(exposedBlockRockMask, segmentDominance);
            blockAlbedoModulation = lerp(blockAlbedoModulation, 1.06, segmentDominance);
            pass4BSignedDistanceMeters = unioned;
        }
    }

    if (!columnarTetrahedronCache.active && !primarySegment.active) {
        commitSharpFallbackPrecomputeTag(
            visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, sparseSdfSharpPrecomputeSmoothTurfTag);
        return;
    }

    SharpMantleScalarTerms mantleTerms;
    float centerDistanceMeters = 0.0;
    float crossfadeWeight = 0.0;
    float gradientStepMeters = 0.008;
    float3 axisSign = float3(-1.0, -1.0, -1.0);
    float fluidMask = 0.0;
    prepareSharpMantleAndForwardPass(
        gridUniforms, pixel, columnContext, recipe, slopeGradient, columnarWeight, pass4BSignedDistanceMeters,
        baseSignedDistanceMeters, stackWeight, carvingEnvelope, mantleTerms, centerDistanceMeters, crossfadeWeight,
        gradientStepMeters, axisSign, fluidMask);
    const float sampleDistanceX = evaluateColumnarTapDistanceMeters(
        float3(axisSign.x * gradientStepMeters, 0.0, 0.0), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, activeColumnarWeight, fanWarpCache,
        columnarTetrahedronCache, primarySegment, secondarySegment, segmentSinkOffsetMeters, mantleTerms, stackWeight,
        carvingEnvelope);
    const float sampleDistanceY = evaluateColumnarTapDistanceMeters(
        float3(0.0, axisSign.y * gradientStepMeters, 0.0), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, activeColumnarWeight, fanWarpCache,
        columnarTetrahedronCache, primarySegment, secondarySegment, segmentSinkOffsetMeters, mantleTerms, stackWeight,
        carvingEnvelope);
    const float sampleDistanceZ = evaluateColumnarTapDistanceMeters(
        float3(0.0, 0.0, axisSign.z * gradientStepMeters), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, activeColumnarWeight, fanWarpCache,
        columnarTetrahedronCache, primarySegment, secondarySegment, segmentSinkOffsetMeters, mantleTerms, stackWeight,
        carvingEnvelope);
    finalizeSharpForwardDifferenceAndCommit(
        surfaceUniforms, visibilityPayloadTexture, visibilityDepthBuffer, resolvedSurfaceBuffer, pixel,
        centerDistanceMeters, float3(sampleDistanceX, sampleDistanceY, sampleDistanceZ), axisSign, gradientStepMeters,
        crossfadeWeight, creviceProximity, exposedBlockRockMask, blockAlbedoModulation, blockMineralTintBias,
        pass4BSignedDistanceMeters);
}
