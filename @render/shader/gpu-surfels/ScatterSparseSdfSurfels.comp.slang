// Cohesive Band A GPU surfel scatter kernel (276 lines): scans each newly-baked 9x9x9 Band A SDF brick for
// |sdf| < voxelSize crossings, runs 2 Newton-Raphson isosurface projections, orients frames by gradSdf(p), and writes
// compact 24 B data-driven surfels into the persistent brick-coupled GPU pool (ALWAYS cycle = false).
#include "gpu-surfels/GpuSurfelSubstrateProfile.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer scatterJobs : register(t2, space0);
ByteAddressBuffer columnContextClipmap : register(t3, space0);
ByteAddressBuffer stackRecipes : register(t4, space0);
ByteAddressBuffer stratigraphyRecords : register(t5, space0);
RWStructuredBuffer<GpuSurfelRecord> surfelPoolBuffer : register(u0, space1);
RWStructuredBuffer<GpuSurfelBrickSummary> brickScatterSummaryBuffer : register(u1, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<uint4> scatterDispatchHeader : register(b1, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<uint4> scatterDispatchHeader;
StructuredBuffer<SparseSdfBrickBakeJob> scatterJobs;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
RWStructuredBuffer<GpuSurfelRecord> surfelPoolBuffer;
RWStructuredBuffer<GpuSurfelBrickSummary> brickScatterSummaryBuffer;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
#endif

groupshared uint sharedActiveSurfelCount;
groupshared uint sharedMinimumElevationOrdered;
groupshared uint sharedMaximumElevationOrdered;

SparseSdfBrickBakeJob loadSurfelScatterJob(uint jobIndex) {
#ifdef DERIVEAN_DXIL
    return scatterJobs.Load<SparseSdfBrickBakeJob>(jobIndex * 32u);
#else
    return scatterJobs[jobIndex];
#endif
}

GpuColumnContextCell loadScatterClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadScatterStackRecipe(uint index) {
#ifdef DERIVEAN_DXIL
    return stackRecipes.Load<GpuGeologicalStackRecipe>(index * 208u);
#else
    return stackRecipes[index];
#endif
}

GpuColumnStratigraphyRecord loadScatterStratigraphyRecord(uint index) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load<GpuColumnStratigraphyRecord>(index * 528u);
#else
    return stratigraphyRecords[index];
#endif
}

GpuColumnContextCell sampleScatterColumnContext(SparseSdfGridUniforms grid, float2 chartXZ) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    GpuColumnContextCell fineCell = blendColumnContextCells(
        loadScatterClipmapCell(corners.index00), loadScatterClipmapCell(corners.index10),
        loadScatterClipmapCell(corners.index01), loadScatterClipmapCell(corners.index11), corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            loadScatterClipmapCell(coarseCorners.index00), loadScatterClipmapCell(coarseCorners.index10),
            loadScatterClipmapCell(coarseCorners.index01), loadScatterClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, corners.coarseRingBlendWeight);
    }
    return fineCell;
}

float sampleBrickAtlasLocalDistance(uint slotIndex, float3 localCellCoordinate) {
    const float3 atlasTextureCoordinates = computeSparseSdfAtlasTextureCoordinates(slotIndex, localCellCoordinate);
    return sparseSdfBrickAtlas.SampleLevel(atlasTextureCoordinates, 0.0).r;
}

float sampleSeamlessBrickSdfMeters(float3 chartPointMeters, uint ringIndex, uint slotIndex,
                                   float3 brickOriginChartMeters, float inverseVoxelSize) {
    const float3 localCell = (chartPointMeters - brickOriginChartMeters) * inverseVoxelSize;
    if (all(localCell >= float3(0.05, 0.05, 0.05)) && all(localCell <= float3(7.95, 7.95, 7.95))) {
        return sampleBrickAtlasLocalDistance(slotIndex, localCell);
    }
    const SparseSdfRingQuery query = sampleSparseSdfBrickPool(
        gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, chartPointMeters, ringIndex);
    return query.valid ? query.signedDistanceMeters : sampleBrickAtlasLocalDistance(slotIndex, localCell);
}

float3 sampleSeamlessBrickSdfGradient(float3 chartPointMeters, float stepMeters, uint ringIndex, uint slotIndex,
                                      float3 brickOriginChartMeters, float inverseVoxelSize) {
    const float3 directionZero = float3(1.0, -1.0, -1.0);
    const float3 directionOne = float3(-1.0, -1.0, 1.0);
    const float3 directionTwo = float3(-1.0, 1.0, -1.0);
    const float3 directionThree = float3(1.0, 1.0, 1.0);
    const float sampleZero = sampleSeamlessBrickSdfMeters(
        chartPointMeters + directionZero * stepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
    const float sampleOne = sampleSeamlessBrickSdfMeters(
        chartPointMeters + directionOne * stepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
    const float sampleTwo = sampleSeamlessBrickSdfMeters(
        chartPointMeters + directionTwo * stepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
    const float sampleThree = sampleSeamlessBrickSdfMeters(
        chartPointMeters + directionThree * stepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
    return (directionZero * sampleZero + directionOne * sampleOne + directionTwo * sampleTwo +
            directionThree * sampleThree) *
           (0.25 / max(stepMeters, 1.0e-4));
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint jobIndex = groupIdentifier.x;
    if (jobIndex >= scatterDispatchHeader.x) {
        return;
    }
    const uint localThreadIndex = groupThreadIdentifier.x;
    if (localThreadIndex == 0u) {
        sharedActiveSurfelCount = 0u;
        sharedMinimumElevationOrdered = 0xFFFFFFFFu;
        sharedMaximumElevationOrdered = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const SparseSdfBrickBakeJob job = loadSurfelScatterJob(jobIndex);
    const uint slotIndex = job.atlasSlotAndFlags.x;
    if (slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    const uint ringIndex = uint(job.brickOriginAndRing.w);
    int3 unusedRingOrigin;
    uint3 unusedRingDimensions;
    float brickEdgeMeters = 1.0;
    fetchSparseSdfRingDescriptor(gridUniforms, ringIndex, unusedRingOrigin, unusedRingDimensions, brickEdgeMeters);

    const float voxelSizeMeters = brickEdgeMeters * 0.125;
    const float inverseVoxelSize = 1.0 / max(voxelSizeMeters, 1.0e-4);
    const float3 brickOriginChartMeters = float3(job.brickOriginAndRing.xyz) * brickEdgeMeters;
    const uint cellX = localThreadIndex & 7u;
    const uint cellZ = localThreadIndex >> 3u;

    // World-locked deterministic sub-cell horizontal jitter prevents grid aliasing and stays frozen across camera motion.
    const int3 globalColumnKey = job.brickOriginAndRing.xyz * 8 + int3(int(cellX), 0, int(cellZ));
    const uint planetSeedWord =
        uint(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(gridUniforms.anchorWorldFractionAndSeedHigh.w);
    const uint columnSeed = hashSparseSdfInteger(
        uint(globalColumnKey.x) * 73856093u ^ uint(globalColumnKey.y) * 19349663u ^
        uint(globalColumnKey.z) * 83492791u ^ planetSeedWord ^ (ringIndex * 0x9E3779B9u));
    const float jitterX = lerp(0.10, 0.90, evaluateSurfelHashUnitFloat(columnSeed ^ 0xA1B2C3D4u));
    const float jitterZ = lerp(0.10, 0.90, evaluateSurfelHashUnitFloat(columnSeed ^ 0x5E6F7A8Bu));
    const float localSampleX = float(cellX) + jitterX;
    const float localSampleZ = float(cellZ) + jitterZ;

    // Scan vertical column through the 9x9x9 brick for an upward solid->air crossing (sdf <= 0 -> sdf >= 0) so
    // downward-facing overhang/bridge ceilings never shadow out the upward-facing caprock top above.
    bool foundUpwardCrossing = false;
    bool foundCandidate = false;
    float candidateLocalY = 0.0;
    float bestAbsoluteDistance = voxelSizeMeters * 1.15;
    float previousSdf = sampleBrickAtlasLocalDistance(slotIndex, float3(localSampleX, 0.0, localSampleZ));
    [loop]
    for (uint layerY = 0u; layerY < 8u; ++layerY) {
        const float nextSdf = sampleBrickAtlasLocalDistance(slotIndex, float3(localSampleX, float(layerY + 1u), localSampleZ));
        if (previousSdf <= 0.0 && nextSdf >= 0.0) {
            const float denominator = previousSdf - nextSdf;
            const float crossingFraction = abs(denominator) > 1.0e-5 ? saturate(previousSdf / denominator) : 0.5;
            candidateLocalY = float(layerY) + crossingFraction;
            foundCandidate = true;
            foundUpwardCrossing = true;
            break;
        }
        const float absoluteCurrent = abs(previousSdf);
        if (absoluteCurrent < bestAbsoluteDistance) {
            bestAbsoluteDistance = absoluteCurrent;
            candidateLocalY = float(layerY);
            foundCandidate = true;
        }
        previousSdf = nextSdf;
    }
    if (!foundUpwardCrossing && abs(previousSdf) < bestAbsoluteDistance) {
        bestAbsoluteDistance = abs(previousSdf);
        candidateLocalY = 8.0;
        foundCandidate = true;
    }

    GpuSurfelRecord outputRecord = makeInactiveGpuSurfelRecord();
    if (foundCandidate) {
        float3 projectedPointMeters =
            brickOriginChartMeters + float3(localSampleX, candidateLocalY, localSampleZ) * voxelSizeMeters;
        const float gradientStepMeters = clamp(voxelSizeMeters * 0.42, 0.045, 0.38);

        // Two Newton-Raphson projections onto the exact Band A SDF zero isosurface: p -= sdf(p) * grad(p) / |grad(p)|^2.
        [unroll]
        for (uint iterationIndex = 0u; iterationIndex < 2u; ++iterationIndex) {
            const float signedDistanceMeters = sampleSeamlessBrickSdfMeters(
                projectedPointMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
            const float3 gradientVector = sampleSeamlessBrickSdfGradient(
                projectedPointMeters, gradientStepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
            const float gradientLengthSquared = dot(gradientVector, gradientVector);
            if (gradientLengthSquared > 1.0e-5) {
                const float stepMeters = clamp(signedDistanceMeters / gradientLengthSquared, -voxelSizeMeters, voxelSizeMeters);
                projectedPointMeters -= gradientVector * stepMeters;
            }
        }

        const float residualSdfMeters = abs(sampleSeamlessBrickSdfMeters(
            projectedPointMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize));
        // Enforce half-open vertical ownership [origin.y, origin.y + edge) so vertically stacked bricks never
        // double-spawn 2x horizontal contour stripes, while retaining +-0.10 voxel lateral margin on xz.
        const float lateralMarginMeters = voxelSizeMeters * 0.10;
        const float2 brickHorizontalMinimum =
            brickOriginChartMeters.xz - float2(lateralMarginMeters, lateralMarginMeters);
        const float2 brickHorizontalMaximum =
            brickOriginChartMeters.xz + float2(brickEdgeMeters + lateralMarginMeters, brickEdgeMeters + lateralMarginMeters);
        const bool insideOwnedBrick = all(projectedPointMeters.xz >= brickHorizontalMinimum) &&
                                      all(projectedPointMeters.xz <= brickHorizontalMaximum) &&
                                      projectedPointMeters.y >= brickOriginChartMeters.y &&
                                      projectedPointMeters.y < (brickOriginChartMeters.y + brickEdgeMeters);
        if (insideOwnedBrick && residualSdfMeters < voxelSizeMeters * 0.42) {
            const float3 finalGradient = sampleSeamlessBrickSdfGradient(
                projectedPointMeters, gradientStepMeters, ringIndex, slotIndex, brickOriginChartMeters, inverseVoxelSize);
            const float finalGradientLength = length(finalGradient);
            const float3 surfaceChartNormalUnit =
                finalGradientLength > 1.0e-5 ? (finalGradient / finalGradientLength) : float3(0.0, 1.0, 0.0);

            const GpuColumnContextCell columnContext = sampleScatterColumnContext(gridUniforms, projectedPointMeters.xz);
            const uint packedMetadata = columnContext.packedMetadata;
            const GpuGeologicalStackRecipe stackRecipe = loadScatterStackRecipe(packedMetadata & 0x3FFu);
            const GpuColumnStratigraphyRecord stratigraphyRecord =
                loadScatterStratigraphyRecord((packedMetadata >> 10u) & 0x3FFu);

            UnpackedGpuSurfel synthesizedSurfel;
            if (synthesizeDataDrivenSurfelAtSurface(gridUniforms, projectedPointMeters, surfaceChartNormalUnit, ringIndex,
                                                    columnSeed, columnContext, stackRecipe, stratigraphyRecord,
                                                    synthesizedSurfel)) {
                outputRecord = packGpuSurfelRecord(synthesizedSurfel);
                uint previousActiveCount = 0u;
                InterlockedAdd(sharedActiveSurfelCount, 1u, previousActiveCount);
                const uint orderedElevation = encodeOrderedSortableFloat(synthesizedSurfel.chartPositionMeters.y);
                uint previousMinimumElevation = 0u;
                uint previousMaximumElevation = 0u;
                InterlockedMin(sharedMinimumElevationOrdered, orderedElevation, previousMinimumElevation);
                InterlockedMax(sharedMaximumElevationOrdered, orderedElevation, previousMaximumElevation);
                if (previousActiveCount == 0xFFFFFFFFu && previousMinimumElevation == 0u &&
                    previousMaximumElevation == 0u) {
                    outputRecord = makeInactiveGpuSurfelRecord();
                }
            }
        }
    }

    const uint surfelPoolIndex = slotIndex * gpuSurfelSlotsPerBrick + localThreadIndex;
    surfelPoolBuffer[surfelPoolIndex] = outputRecord;
    GroupMemoryBarrierWithGroupSync();

    if (localThreadIndex == 0u) {
        const uint activeCount = sharedActiveSurfelCount;
        const float minimumElevation =
            activeCount > 0u ? decodeOrderedSortableFloat(sharedMinimumElevationOrdered) : brickOriginChartMeters.y;
        const float maximumElevation = activeCount > 0u ? decodeOrderedSortableFloat(sharedMaximumElevationOrdered)
                                                        : (brickOriginChartMeters.y + brickEdgeMeters);
        GpuSurfelBrickSummary summary;
        summary.surfelCountAndElevationBounds = uint4(activeCount, asuint(minimumElevation), asuint(maximumElevation), 1u);
        brickScatterSummaryBuffer[slotIndex] = summary;
    }
}
