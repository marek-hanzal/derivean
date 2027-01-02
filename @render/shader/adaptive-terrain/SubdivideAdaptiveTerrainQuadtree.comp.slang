// Parallel per-node evaluation kernel for the Unified Adaptive GPU Terrain Quadtree: computes 9-point Ulrich (2002)
// screen-space geometric error, frustum culling, and observer priority with zero atomics; deterministic prefix-sum
// compaction and scatter execute in CompactAdaptiveTerrainQuadtreeLevel.comp.slang.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer inputQuadtreeNodes : register(t2, space0);
ByteAddressBuffer quadtreeCounters : register(t3, space0);
RWStructuredBuffer<uint> nodeDecisions : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b1, space2);
ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(2, 0)]] StructuredBuffer<AdaptiveTerrainQuadtreeNode> inputQuadtreeNodes;
[[vk::binding(3, 0)]] StructuredBuffer<uint> quadtreeCounters;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> nodeDecisions;
#endif

AdaptiveTerrainQuadtreeNode loadInputQuadtreeNode(uint nodeIndex) {
#ifdef DERIVEAN_DXIL
    return inputQuadtreeNodes.Load<AdaptiveTerrainQuadtreeNode>(nodeIndex * 16u);
#else
    return inputQuadtreeNodes[nodeIndex];
#endif
}

uint loadQuadtreeCounterWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return quadtreeCounters.Load(wordIndex * 4u);
#else
    return quadtreeCounters[wordIndex];
#endif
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
    const uint currentLevel = subdivideUniforms.passModeLevelAndLimits.y;
    const uint maximumLevel = subdivideUniforms.passModeLevelAndLimits.z;
    const uint nextLevelCapacity = subdivideUniforms.passModeLevelAndLimits.w;

    const uint recordedCapacity =
        (currentLevel == 0u)
            ? adaptiveTerrainRootNodeCount
            : loadQuadtreeCounterWord(adaptiveTerrainPerLevelWrittenCapacityWordOffset + currentLevel);
    const uint activeInputCount =
        min(loadQuadtreeCounterWord(5u + currentLevel), min(recordedCapacity, adaptiveTerrainMaximumQueueNodes));
    if (threadIdentifier.x >= activeInputCount) {
        return;
    }

    uint previousEmittedLeaves = 0u;
    for (uint completedLevel = 0u; completedLevel < currentLevel; ++completedLevel) {
        previousEmittedLeaves += loadQuadtreeCounterWord(adaptiveTerrainPerLevelLeafCountWordOffset + completedLevel);
    }
    const uint maximumSafeSplitsThisLevel =
        computeAdaptiveTerrainMaximumSafeSplits(activeInputCount, previousEmittedLeaves, nextLevelCapacity);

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
        nodeDecisions[threadIdentifier.x] = adaptiveTerrainDecisionCulled;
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

    // Adaptive screen-space geometric error (Ulrich 2002) + angular patch size: steep ridges and curved peaks subdivide
    // until projected silhouette chord error <= 1.2 px while flat valleys stay coarse.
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

    nodeDecisions[threadIdentifier.x] =
        wantsSplit ? (containsObserver ? adaptiveTerrainDecisionPrioritySplit : adaptiveTerrainDecisionNormalSplit)
                   : adaptiveTerrainDecisionLeaf;
}
