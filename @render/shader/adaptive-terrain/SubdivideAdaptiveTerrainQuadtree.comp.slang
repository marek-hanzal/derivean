// Cohesive Unified Adaptive GPU Terrain Quadtree Subdivider (269 lines; single compute kernel owning seed/subdivide/
// finalize passes, 9-point Ulrich 2002 screen-space geometric error, frustum culling, and warp-deterministic counters).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer inputQuadtreeNodes : register(t2, space0);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes : register(u0, space1);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes : register(u1, space1);
RWStructuredBuffer<uint> quadtreeCounters : register(u2, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b1, space2);
ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms : register(b2, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms;
Sampler2DArray mesoElevationDeltaArray;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<AdaptiveTerrainQuadtreeNode> inputQuadtreeNodes;
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes;
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
RWStructuredBuffer<uint> quadtreeCounters;
#endif

// Counter layout in quadtreeCounters (64 uints = 256 bytes):
// [0..4]   : SDL_GPUIndexedIndirectDrawCommand {576, leafCount, 0, 0, 0} (byte offset 0)
// [5..21]  : per-level queue counts for levels 0..16 (READ-ONLY for levels <= currentLevel!)
// [24..26] : SDL_GPUIndirectDispatchCommand {leafCount, 1, 1} (byte offset 96, 16-byte aligned)
// [27]     : total split count (diagnostics)
// [32..47] : per-level emitted leaf counts for levels 0..15 (READ-ONLY for levels < currentLevel!)
// [48..63] : per-level exact written child capacity for levels 0..15 (enforces zero leaf overflow & zero holes!)
static const uint adaptiveTerrainIndirectDispatchWordOffset = 24u;
static const uint adaptiveTerrainPerLevelLeafCountWordOffset = 32u;
static const uint adaptiveTerrainPerLevelWrittenCapacityWordOffset = 48u;

AdaptiveTerrainQuadtreeNode loadInputQuadtreeNode(uint nodeIndex) {
#ifdef DERIVEAN_DXIL
    return inputQuadtreeNodes.Load<AdaptiveTerrainQuadtreeNode>(nodeIndex * 16u);
#else
    return inputQuadtreeNodes[nodeIndex];
#endif
}

void emitLeafPatchSafe(AdaptiveTerrainQuadtreeNode node, uint currentLevel) {
    uint leafSlot = 0u;
    InterlockedAdd(quadtreeCounters[1u], 1u, leafSlot);
    InterlockedAdd(quadtreeCounters[adaptiveTerrainPerLevelLeafCountWordOffset + currentLevel], 1u);
    if (leafSlot < adaptiveTerrainMaximumLeafPatches) {
        leafPatchNodes[leafSlot] = node;
    }
}

float sampleAdaptiveElevationPoint(float2 chartPositionMeters, float spacingHintMeters) {
    float unusedSlope = 0.0;
    uint unusedMolten = 0u;
    return sampleTerrainMeshletSolidElevationMeters(
        columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
        spacingHintMeters, unusedSlope, unusedMolten);
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint passMode = subdivideUniforms.passModeLevelAndLimits.x;
    const uint currentLevel = subdivideUniforms.passModeLevelAndLimits.y;
    const uint maximumLevel = subdivideUniforms.passModeLevelAndLimits.z;
    const uint nextLevelCapacity = subdivideUniforms.passModeLevelAndLimits.w;

    if (passMode == 0u) {
        if (threadIdentifier.x == 0u) {
            quadtreeCounters[0u] = gpuTerrainMeshletTotalIndexCount;
            quadtreeCounters[1u] = 0u;
            quadtreeCounters[2u] = 0u;
            quadtreeCounters[3u] = 0u;
            quadtreeCounters[4u] = 0u;
            quadtreeCounters[5u] = adaptiveTerrainRootNodeCount;
            [unroll]
            for (uint slotIndex = 6u; slotIndex < 64u; ++slotIndex) {
                quadtreeCounters[slotIndex] = 0u;
            }
            quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset] = adaptiveTerrainRootNodeCount;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 1u] = 1u;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 2u] = 1u;
        }
        if (threadIdentifier.x < adaptiveTerrainRootNodeCount) {
            const uint cellEast = threadIdentifier.x % adaptiveTerrainRootGridSide;
            const uint cellSouth = threadIdentifier.x / adaptiveTerrainRootGridSide;
            const float rootEdgeMeters = adaptiveTerrainDomainSpanMeters / float(adaptiveTerrainRootGridSide);
            AdaptiveTerrainQuadtreeNode rootNode;
            rootNode.originEdgeAndLevel = float4(
                -adaptiveTerrainDomainHalfExtentMeters + float(cellEast) * rootEdgeMeters,
                -adaptiveTerrainDomainHalfExtentMeters + float(cellSouth) * rootEdgeMeters,
                rootEdgeMeters,
                0.0);
            outputQuadtreeNodes[threadIdentifier.x] = rootNode;
        }
        return;
    }

    if (passMode == 2u) {
        if (threadIdentifier.x == 0u) {
            const uint clampedLeafCount = min(quadtreeCounters[1u], adaptiveTerrainMaximumLeafPatches);
            quadtreeCounters[1u] = clampedLeafCount;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset] = clampedLeafCount;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 1u] = 1u;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 2u] = 1u;
        }
        return;
    }

    // Clamp activeInputCount to the exact written child capacity recorded by the parent pass (prevents reading
    // uninitialized queue slots when a parent pass hits its leaf-budget split cap).
    const uint recordedCapacity =
        (currentLevel == 0u) ? adaptiveTerrainRootNodeCount
                             : quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset + currentLevel];
    const uint activeInputCount =
        min(quadtreeCounters[5u + currentLevel], min(recordedCapacity, adaptiveTerrainMaximumQueueNodes));
    if (threadIdentifier.x >= activeInputCount) {
        return;
    }

    // 100% WARP-ORDER-INDEPENDENT budget check using ONLY read-only counters from strictly earlier passes!
    // Compute BEFORE frustum culling so thread 0 unconditionally records exact written child capacity for level+1.
    uint previousEmittedLeaves = 0u;
    for (uint completedLevel = 0u; completedLevel < currentLevel; ++completedLevel) {
        previousEmittedLeaves += quadtreeCounters[adaptiveTerrainPerLevelLeafCountWordOffset + completedLevel];
    }
    const uint reservedMinimumLeaves = previousEmittedLeaves + activeInputCount;
    const uint remainingLeafHeadroom = (adaptiveTerrainMaximumLeafPatches > reservedMinimumLeaves)
                                           ? (adaptiveTerrainMaximumLeafPatches - reservedMinimumLeaves)
                                           : 0u;
    const uint maximumQueueSplits = min(nextLevelCapacity, adaptiveTerrainMaximumQueueNodes) >> 2u;
    const uint maximumSafeSplitsThisLevel = min(maximumQueueSplits, remainingLeafHeadroom / 3u);
    const uint effectiveNextLevelChildCapacity = maximumSafeSplitsThisLevel * 4u;
    if (threadIdentifier.x == 0u && currentLevel < adaptiveTerrainMaximumLevel) {
        quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset + currentLevel + 1u] =
            effectiveNextLevelChildCapacity;
    }

    const AdaptiveTerrainQuadtreeNode node = loadInputQuadtreeNode(threadIdentifier.x);
    const float2 originMeters = node.originEdgeAndLevel.xy;
    const float edgeMeters = node.originEdgeAndLevel.z;
    const float halfEdgeMeters = edgeMeters * 0.5;
    const float2 centerMeters = originMeters + float2(halfEdgeMeters, halfEdgeMeters);
    const float planetRadiusMeters = max(subdivideUniforms.eyeProjectedAndPlanetRadius.w, 1.0);
    const float spacingHintMeters = edgeMeters * (1.0 / float(gpuTerrainMeshletQuadsPerSide));

    // 9-point elevation probe (4 corners + 4 edge midpoints + center) captures sharp alpine peaks, knife ridges, and
    // saddle notches inside every patch for true Ulrich (2002) screen-space geometric error subdivision.
    const float elevationCenter = sampleAdaptiveElevationPoint(centerMeters, spacingHintMeters);
    const float elevation00 = sampleAdaptiveElevationPoint(originMeters, spacingHintMeters);
    const float elevation10 = sampleAdaptiveElevationPoint(originMeters + float2(edgeMeters, 0.0), spacingHintMeters);
    const float elevation01 = sampleAdaptiveElevationPoint(originMeters + float2(0.0, edgeMeters), spacingHintMeters);
    const float elevation11 =
        sampleAdaptiveElevationPoint(originMeters + float2(edgeMeters, edgeMeters), spacingHintMeters);
    const float elevationNorth =
        sampleAdaptiveElevationPoint(originMeters + float2(halfEdgeMeters, 0.0), spacingHintMeters);
    const float elevationSouth =
        sampleAdaptiveElevationPoint(originMeters + float2(halfEdgeMeters, edgeMeters), spacingHintMeters);
    const float elevationWest =
        sampleAdaptiveElevationPoint(originMeters + float2(0.0, halfEdgeMeters), spacingHintMeters);
    const float elevationEast =
        sampleAdaptiveElevationPoint(originMeters + float2(edgeMeters, halfEdgeMeters), spacingHintMeters);

    const float minimumCorner = min(min(elevation00, elevation10), min(elevation01, elevation11));
    const float maximumCorner = max(max(elevation00, elevation10), max(elevation01, elevation11));
    const float minimumMidpoint = min(min(elevationNorth, elevationSouth), min(elevationWest, elevationEast));
    const float maximumMidpoint = max(max(elevationNorth, elevationSouth), max(elevationWest, elevationEast));
    const float minimumElevation = min(elevationCenter, min(minimumCorner, minimumMidpoint));
    const float maximumElevation = max(elevationCenter, max(maximumCorner, maximumMidpoint));
    const float elevationRangeMeters = maximumElevation - minimumElevation;
    const float centerDeviationMeters =
        abs(elevationCenter - 0.25 * (elevation00 + elevation10 + elevation01 + elevation11));
    const float northDeviationMeters = abs(elevationNorth - 0.5 * (elevation00 + elevation10));
    const float southDeviationMeters = abs(elevationSouth - 0.5 * (elevation01 + elevation11));
    const float westDeviationMeters = abs(elevationWest - 0.5 * (elevation00 + elevation01));
    const float eastDeviationMeters = abs(elevationEast - 0.5 * (elevation10 + elevation11));
    const float midpointDeviationMeters =
        max(centerDeviationMeters, max(max(northDeviationMeters, southDeviationMeters),
                                       max(westDeviationMeters, eastDeviationMeters)));
    const float midElevationMeters = 0.5 * (minimumElevation + maximumElevation);

    float3 unusedOutwardUnit;
    const float3 projectedCenter = projectPlanetChartPointToAnchorMeters(
        planetRadiusMeters, centerMeters, midElevationMeters, unusedOutwardUnit);
    const float3 centerEyeRelative = projectedCenter - subdivideUniforms.eyeProjectedAndPlanetRadius.xyz;
    // Conservative bounding sphere accounts for planetary curvature sagitta (edge^2 / 8R), steep alpine relief span,
    // and skirts so steep cliff edges near the camera never get falsely frustum-culled while looking up or sideways.
    const float curvatureSagittaMeters = (edgeMeters * edgeMeters) / max(8.0 * planetRadiusMeters, 1.0);
    const float skirtMarginMeters = clamp(edgeMeters * 0.08, 0.25, 180.0);
    const float reliefPaddingMeters = max(elevationRangeMeters * 0.75, min(edgeMeters * 0.28, 420.0));
    const float sphereRadiusMeters =
        halfEdgeMeters * 1.45 + reliefPaddingMeters + curvatureSagittaMeters + skirtMarginMeters + 48.0;

    const float2 horizontalDeltaObserver = centerMeters - subdivideUniforms.observerChartAndAltitude.xy;
    const float horizontalDistanceMeters = length(horizontalDeltaObserver);
    // Keep only the immediate patches touching the player's feet force-refined (4..9 patches at Level 15) instead of
    // forcing hundreds of behind-camera micro-patches that compete for leaf capacity in tight canyon ditches.
    const bool containsObserver =
        abs(horizontalDeltaObserver.x) <= (halfEdgeMeters * 1.15 + 4.0) &&
        abs(horizontalDeltaObserver.y) <= (halfEdgeMeters * 1.15 + 4.0);
    const bool keepForShadowCaster =
        horizontalDistanceMeters < (subdivideUniforms.projectionAndErrorThresholds.z + halfEdgeMeters * 1.42);
    const bool insideCameraFrustum =
        containsObserver ||
        isAdaptiveTerrainSphereInsideFrustum(subdivideUniforms.frustumPlanes, centerEyeRelative, sphereRadiusMeters);
    if (!insideCameraFrustum && !keepForShadowCaster) {
        return;
    }

    const float deterministicPressureScale =
        (maximumSafeSplitsThisLevel == 0u)
            ? 1.0e6
            : max(1.0, float(activeInputCount) / max(float(maximumSafeSplitsThisLevel) * 0.72, 1.0));

    const float centerDistanceMeters = max(length(centerEyeRelative) - halfEdgeMeters * 1.15, 1.0);
    const float focalLengthPixels = max(subdivideUniforms.projectionAndErrorThresholds.x, 100.0);
    const float targetPatchPixels = max(subdivideUniforms.projectionAndErrorThresholds.y, 8.0) * deterministicPressureScale;
    const float projectedEdgePixels = (edgeMeters * focalLengthPixels) / centerDistanceMeters;

    // Adaptive screen-space geometric error (Ulrich 2002) + angular patch size: steep ridges & curved peaks subdivide
    // until projected silhouette chord error <= 1.2 px (eliminating visible peak morphing & sawtooth ridge teeth)
    // while flat valleys stay coarse.
    const float slopeRatio = elevationRangeMeters / max(edgeMeters, 4.0);
    const float curvatureRatio = midpointDeviationMeters / max(edgeMeters, 4.0);
    const float reliefPriorityFactor = clamp(0.60 + 0.65 * slopeRatio + 1.45 * curvatureRatio, 0.60, 2.20);
    const float geometricErrorMeters = max(midpointDeviationMeters * 0.25, elevationRangeMeters * 0.045);
    const float projectedGeometricErrorPixels = (geometricErrorMeters * focalLengthPixels) / centerDistanceMeters;
    const float maximumGeometricErrorPixels = adaptiveTerrainMaximumGeometricErrorPixels * deterministicPressureScale;

    const bool wantsSplit =
        (maximumSafeSplitsThisLevel > 0u) &&
        (insideCameraFrustum
             ? ((currentLevel < maximumLevel) &&
                (containsObserver || (projectedEdgePixels * reliefPriorityFactor > targetPatchPixels) ||
                 (projectedGeometricErrorPixels > maximumGeometricErrorPixels)))
             : (keepForShadowCaster && currentLevel < 7u && currentLevel < maximumLevel));

    if (wantsSplit && effectiveNextLevelChildCapacity >= 4u) {
        uint childBaseSlot = 0u;
        InterlockedAdd(quadtreeCounters[5u + currentLevel + 1u], 4u, childBaseSlot);
        if (childBaseSlot + 4u <= effectiveNextLevelChildCapacity) {
            const float nextLevelFloat = float(currentLevel + 1u);
            AdaptiveTerrainQuadtreeNode child00;
            child00.originEdgeAndLevel = float4(originMeters.x, originMeters.y, halfEdgeMeters, nextLevelFloat);
            AdaptiveTerrainQuadtreeNode child10;
            child10.originEdgeAndLevel =
                float4(originMeters.x + halfEdgeMeters, originMeters.y, halfEdgeMeters, nextLevelFloat);
            AdaptiveTerrainQuadtreeNode child01;
            child01.originEdgeAndLevel =
                float4(originMeters.x, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
            AdaptiveTerrainQuadtreeNode child11;
            child11.originEdgeAndLevel = float4(
                originMeters.x + halfEdgeMeters, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
            outputQuadtreeNodes[childBaseSlot + 0u] = child00;
            outputQuadtreeNodes[childBaseSlot + 1u] = child10;
            outputQuadtreeNodes[childBaseSlot + 2u] = child01;
            outputQuadtreeNodes[childBaseSlot + 3u] = child11;
            InterlockedAdd(quadtreeCounters[27u], 1u);
            return;
        }
    }

    emitLeafPatchSafe(node, currentLevel);
}
