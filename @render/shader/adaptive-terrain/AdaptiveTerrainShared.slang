// Shared constants, node layouts, budget math, and frustum helpers for the Unified Adaptive GPU Terrain Quadtree
// (Ulrich 2002; Uludag 2014; Karis, Stubbe & Wihlidal 2021; docs/credits.md; strictly <= 250 lines).
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"

static const uint adaptiveTerrainRootGridSide = 8u;
static const uint adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
static const uint adaptiveTerrainMaximumLevel = 15u;
static const uint adaptiveTerrainMaximumQueueNodes = 8192u;
static const uint adaptiveTerrainMaximumLeafPatches = 20480u;
static const uint adaptiveTerrainCounterWordCount = 64u;
static const uint adaptiveTerrainIndirectDispatchParitySlotCount = (adaptiveTerrainMaximumLevel + 2u) / 2u;
static const uint adaptiveTerrainIndirectDispatchSlotWordStride = 8u;
static const float adaptiveTerrainMaximumGeometricErrorPixels = 0.50;
static const float adaptiveTerrainDomainHalfExtentMeters = 524288.0;
static const float adaptiveTerrainDomainSpanMeters = adaptiveTerrainDomainHalfExtentMeters * 2.0;

// Counter layout in quadtreeCounters (64 uints = 256 bytes):
// [0..4]   : SDL_GPUIndexedIndirectDrawCommand {576, leafCount, 0, 0, 0} (byte offset 0)
// [5..21]  : per-level exact node queue counts for levels 0..16 (written only by prior level's compact pass)
// [24..26] : SDL_GPUIndirectDispatchCommand {leafCount, 1, 1} (byte offset 96, 16-byte aligned)
// [27]     : total accepted split count across all levels (diagnostics)
// [28]     : total split requests clamped by level/leaf budget saturation (diagnostics)
// [29]     : deterministic total Hi-Z occluded node count across all levels (zero atomics)
// [30]     : deterministic total frustum-culled node count across all levels (zero atomics)
// [32..47] : per-level emitted leaf counts for levels 0..15 (read-only for levels < currentLevel)
// [48..63] : per-level exact written child capacity for levels 0..15 (enforces zero leaf overflow and zero holes)
static const uint adaptiveTerrainIndirectDispatchWordOffset = 24u;
static const uint adaptiveTerrainTotalAcceptedSplitsWordOffset = 27u;
static const uint adaptiveTerrainSaturatedSplitRejectionsWordOffset = 28u;
static const uint adaptiveTerrainHiZCulledCountWordOffset = 29u;
static const uint adaptiveTerrainFrustumCulledCountWordOffset = 30u;
static const uint adaptiveTerrainPerLevelLeafCountWordOffset = 32u;
static const uint adaptiveTerrainPerLevelWrittenCapacityWordOffset = 48u;

// Per-node evaluation decisions passed from SubdivideAdaptiveTerrainQuadtree to CompactAdaptiveTerrainQuadtreeLevel.
static const uint adaptiveTerrainDecisionCulled = 0u;
static const uint adaptiveTerrainDecisionLeaf = 1u;
static const uint adaptiveTerrainDecisionNormalSplit = 2u;
static const uint adaptiveTerrainDecisionPrioritySplit = 3u;
static const uint adaptiveTerrainDecisionHiZCulled = 4u;

// Matches C++ AdaptiveTerrainQuadtreeNode (16 bytes, std140/std430).
struct AdaptiveTerrainQuadtreeNode {
    // x = originWestMeters, y = originNorthMeters, z = edgeMeters, w = float(level) + quantizedMorph * (1 / 256).
    float4 originEdgeAndLevel;
};

// Matches C++ AdaptiveTerrainSubdivideUniforms (288 bytes, 18 x 16B std140).
struct AdaptiveTerrainSubdivideUniforms {
    float4 frustumPlanes[6];
    float4x4 hiZViewProjection;
    // xyz = eyeProjectedMeters, w = planetRadiusMeters.
    float4 eyeProjectedAndPlanetRadius;
    // x = focalLengthPixels, y = targetPatchPixels, z = shadowCasterKeepRadiusMeters, w = currentCapacity.
    float4 projectionAndErrorThresholds;
    // x = observerChartEastMeters, y = observerChartSouthMeters, z = observerAltitudeMeters, w = reserved.
    float4 observerChartAndAltitude;
    // x = passMode (0=seed, 1=subdivide/compact), y = currentLevel, z = maximumLevel, w = nextLevelCapacity.
    uint4 passModeLevelAndLimits;
    // xyz = currentEyeProjectedMeters - hiZPreviousEyeProjectedMeters, w = hiZNearPlaneMeters.
    float4 hiZEyeDeltaAndNearPlaneMeters;
    // xy = normalized viewport origin in Hi-Z texture, zw = normalized viewport scale in Hi-Z texture.
    float4 hiZViewportOriginAndScaleNormalized;
    // x = hiZWidthPixels, y = hiZHeightPixels, z = hiZMipCount, w = hiZEnabled (0 or 1).
    uint4 hiZDimensionsAndEnabled;
    // x = guardBandPixels, y = verticalMotionMarginMeters, z = depthBias, w = reserved.
    float4 hiZGuardBandAndMotionMargin;
};

uint computeAdaptiveTerrainMaximumSafeSplits(uint activeInputCount, uint previousEmittedLeaves, uint nextLevelCapacity) {
    const uint reservedMinimumLeaves = previousEmittedLeaves + activeInputCount;
    const uint remainingLeafHeadroom = (adaptiveTerrainMaximumLeafPatches > reservedMinimumLeaves)
                                           ? (adaptiveTerrainMaximumLeafPatches - reservedMinimumLeaves)
                                           : 0u;
    const uint maximumQueueSplits = min(nextLevelCapacity, adaptiveTerrainMaximumQueueNodes) >> 2u;
    return min(maximumQueueSplits, remainingLeafHeadroom / 3u);
}

bool isAdaptiveTerrainSphereInsideFrustum(float4 frustumPlanes[6], float3 sphereCenterEyeRelative,
                                          float sphereRadiusMeters) {
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        if (dot(frustumPlanes[planeIndex].xyz, sphereCenterEyeRelative) + frustumPlanes[planeIndex].w <
            -sphereRadiusMeters) {
            return false;
        }
    }
    return true;
}
