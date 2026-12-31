// Pass 1..9 (Zero-Hole Guaranteed GPU Adaptive Quadtree Subdivision & Frustum Culling):
// Uses per-level child budgets {256, 768, 768, 640, 512, 400, 320, 240} and clamps each level's active input count
// to its exact written capacity so rejected splits never read stale ping-pong slots and total emitted leaves never
// exceed 64 + 3 * 976 = 2,992 (< 3,200 buffer capacity). Mathematically guarantees ZERO overflow and ZERO holes.

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D macroElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D macroMasksTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer inputQuadtreeNodes : register(t2, space0);
RWStructuredBuffer<CatalogMacroQuadtreeNode> outputQuadtreeNodes : register(u0, space1);
RWStructuredBuffer<CatalogMacroQuadtreeNode> leafPatchNodes : register(u1, space1);
RWStructuredBuffer<uint> quadtreeCounters : register(u2, space1);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space2);
ConstantBuffer<CatalogMacroSubdivideUniforms> subdivideUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
ConstantBuffer<CatalogMacroSubdivideUniforms> subdivideUniforms;
Sampler2D macroElevationTexture;
Sampler2D macroMasksTexture;
StructuredBuffer<CatalogMacroQuadtreeNode> inputQuadtreeNodes;
RWStructuredBuffer<CatalogMacroQuadtreeNode> outputQuadtreeNodes;
RWStructuredBuffer<CatalogMacroQuadtreeNode> leafPatchNodes;
RWStructuredBuffer<uint> quadtreeCounters;
#endif

CatalogMacroQuadtreeNode loadInputQuadtreeNode(uint nodeIndex) {
#ifdef DERIVEAN_DXIL
    return inputQuadtreeNodes.Load<CatalogMacroQuadtreeNode>(nodeIndex * 16u);
#else
    return inputQuadtreeNodes[nodeIndex];
#endif
}

float4 sampleMasksAtDomain(float2 domainHorizontalMeters) {
    return macroMasksTexture.SampleLevel(saturate(domainHorizontalToCacheNormalized(domainHorizontalMeters)), 0.0);
}

void emitLeafPatchSafe(CatalogMacroQuadtreeNode node) {
    uint leafSlot = 0u;
    InterlockedAdd(quadtreeCounters[1u], 1u, leafSlot);
    if (leafSlot < catalogMacroMaximumLeafPatches) {
        leafPatchNodes[leafSlot] = node;
    }
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint passMode = subdivideUniforms.passModeLevelAndLimits.x;
    const uint currentLevel = subdivideUniforms.passModeLevelAndLimits.y;
    const uint maximumLevel = subdivideUniforms.passModeLevelAndLimits.z;

    if (passMode == 0u) {
        const uint rootNodeCount = catalogMacroRootGridSide * catalogMacroRootGridSide;
        if (threadIdentifier.x == 0u) {
            quadtreeCounters[0u] = catalogMacroPatchTotalIndexCount;
            quadtreeCounters[1u] = 0u;
            quadtreeCounters[2u] = 0u;
            quadtreeCounters[3u] = 0u;
            quadtreeCounters[4u] = 0u;
            quadtreeCounters[5u] = rootNodeCount;
            [unroll]
            for (uint counterSlot = 6u; counterSlot < 16u; ++counterSlot) {
                quadtreeCounters[counterSlot] = 0u;
            }
            quadtreeCounters[14u] = rootNodeCount;
        }
        if (threadIdentifier.x < rootNodeCount) {
            const uint cellEast = threadIdentifier.x % catalogMacroRootGridSide;
            const uint cellSouth = threadIdentifier.x / catalogMacroRootGridSide;
            const float rootEdgeMeters = catalogMacroDomainSpanMeters / float(catalogMacroRootGridSide);
            CatalogMacroQuadtreeNode rootNode;
            rootNode.originEdgeAndLevel = float4(
                -foldedSlabDomainHalfExtentMeters + float(cellEast) * rootEdgeMeters,
                -foldedSlabDomainHalfExtentMeters + float(cellSouth) * rootEdgeMeters,
                rootEdgeMeters,
                0.0);
            outputQuadtreeNodes[threadIdentifier.x] = rootNode;
        }
        return;
    }

    // Zero-contention per-level child caps: sum of all splits across levels 0..7 is at most 976 -> total leaves <= 2,992
    // (< 3,200 capacity). Clamping activeInputCount to currentLevelCapacity guarantees rejected splits never cause stale
    // ping-pong reads at the next level.
    static const uint maximumChildrenForNextLevel[8] = {256u, 768u, 768u, 640u, 512u, 400u, 320u, 240u};
    const uint currentLevelCapacity =
        (currentLevel == 0u) ? (catalogMacroRootGridSide * catalogMacroRootGridSide)
                             : maximumChildrenForNextLevel[min(currentLevel - 1u, 7u)];
    const uint activeInputCount = min(quadtreeCounters[5u + currentLevel], currentLevelCapacity);
    if (threadIdentifier.x >= activeInputCount) {
        return;
    }

    const CatalogMacroQuadtreeNode node = loadInputQuadtreeNode(threadIdentifier.x);
    const float2 originMeters = node.originEdgeAndLevel.xy;
    const float edgeSpanMeters = node.originEdgeAndLevel.z;
    const float halfEdgeMeters = edgeSpanMeters * 0.5;

    const float elevation00 = sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters);
    const float elevation10 =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(edgeSpanMeters, 0.0));
    const float elevation01 =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(0.0, edgeSpanMeters));
    const float elevation11 =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(edgeSpanMeters, edgeSpanMeters));
    const float elevationCenter =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(halfEdgeMeters, halfEdgeMeters));

    const float4 mask00 = sampleMasksAtDomain(originMeters);
    const float4 mask10 = sampleMasksAtDomain(originMeters + float2(edgeSpanMeters, 0.0));
    const float4 mask01 = sampleMasksAtDomain(originMeters + float2(0.0, edgeSpanMeters));
    const float4 mask11 = sampleMasksAtDomain(originMeters + float2(edgeSpanMeters, edgeSpanMeters));
    const float4 maskCenter = sampleMasksAtDomain(originMeters + float2(halfEdgeMeters, halfEdgeMeters));

    const float minimumElevation =
        min(elevationCenter, min(min(elevation00, elevation10), min(elevation01, elevation11)));
    const float maximumElevation =
        max(elevationCenter, max(max(elevation00, elevation10), max(elevation01, elevation11)));
    const float maximumRockExposure =
        max(maskCenter.x, max(max(mask00.x, mask10.x), max(mask01.x, mask11.x)));
    const float maximumSharpness =
        max(maskCenter.y, max(max(mask00.y, mask10.y), max(mask01.y, mask11.y)));

    const float verticalPaddingMeters = clamp(edgeSpanMeters * 0.75, 45.0, 1200.0);
    const float3 boxMinimumMeters =
        float3(originMeters.x, max(minimumElevation - verticalPaddingMeters, -30.0), originMeters.y);
    const float3 boxMaximumMeters = float3(
        originMeters.x + edgeSpanMeters, maximumElevation + verticalPaddingMeters, originMeters.y + edgeSpanMeters);

    if (!testAxisAlignedBoxAgainstFrustum(macroUniforms, boxMinimumMeters, boxMaximumMeters)) {
        return;
    }

    const float3 cameraOriginMeters = macroUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float3 closestBoxPoint = clamp(cameraOriginMeters, boxMinimumMeters, boxMaximumMeters);
    const float distanceToCameraMeters = max(length(cameraOriginMeters - closestBoxPoint), 4.0);

    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float radiansPerPixel = (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels;
    const float projectedQuadPixels =
        (edgeSpanMeters / float(catalogMacroPatchQuadsPerSide)) / max(distanceToCameraMeters * radiansPerPixel, 1.0e-4);

    const float cornerAverageElevation = 0.25 * (elevation00 + elevation10 + elevation01 + elevation11);
    const float curvatureDeviationMeters = abs(elevationCenter - cornerAverageElevation);
    const float verticalSpanMeters = maximumElevation - minimumElevation;
    const float3 approximatePatchNormal = normalize(float3(
        (elevation00 + elevation01 - elevation10 - elevation11) * 0.5,
        max(edgeSpanMeters, 1.0),
        (elevation00 + elevation10 - elevation01 - elevation11) * 0.5));
    const float3 boxCenterMeters = 0.5 * (boxMinimumMeters + boxMaximumMeters);
    const float3 viewToPatchUnit = normalize(cameraOriginMeters - boxCenterMeters);
    const float grazingSilhouetteFactor = 1.0 - saturate(abs(dot(approximatePatchNormal, viewToPatchUnit)));

    // Balanced relief importance boost concentrates triangles on sharp arêtes, tilted slab scarps, and silhouettes
    // while keeping distant flat floors compact.
    const float reliefImportanceBoost =
        0.62 + maximumRockExposure * 0.34 + maximumSharpness * 0.78 + grazingSilhouetteFactor * 0.58 +
        saturate(curvatureDeviationMeters / max(edgeSpanMeters * 0.16, 6.0)) * 0.55 +
        saturate(verticalSpanMeters / max(edgeSpanMeters * 0.60, 18.0)) * 0.35;
    const float targetQuadPixels = max(macroUniforms.groundBounceIrradianceAndTargetPixels.w, 3.0);
    const float effectiveQuadPixels = projectedQuadPixels * reliefImportanceBoost;

    const bool wantsSubdivision =
        (currentLevel < maximumLevel) && ((currentLevel < 1u) || (effectiveQuadPixels > targetQuadPixels));

    if (wantsSubdivision) {
        const uint childLevelLimit = maximumChildrenForNextLevel[min(currentLevel, 7u)];
        uint childBaseIndex = 0u;
        InterlockedAdd(quadtreeCounters[5u + currentLevel + 1u], 4u, childBaseIndex);
        if (childBaseIndex + 4u <= childLevelLimit) {
            const float nextLevelFloat = float(currentLevel + 1u);
            CatalogMacroQuadtreeNode child00;
            child00.originEdgeAndLevel = float4(originMeters.x, originMeters.y, halfEdgeMeters, nextLevelFloat);
            CatalogMacroQuadtreeNode child10;
            child10.originEdgeAndLevel =
                float4(originMeters.x + halfEdgeMeters, originMeters.y, halfEdgeMeters, nextLevelFloat);
            CatalogMacroQuadtreeNode child01;
            child01.originEdgeAndLevel =
                float4(originMeters.x, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
            CatalogMacroQuadtreeNode child11;
            child11.originEdgeAndLevel = float4(
                originMeters.x + halfEdgeMeters, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
            outputQuadtreeNodes[childBaseIndex + 0u] = child00;
            outputQuadtreeNodes[childBaseIndex + 1u] = child10;
            outputQuadtreeNodes[childBaseIndex + 2u] = child01;
            outputQuadtreeNodes[childBaseIndex + 3u] = child11;
            return;
        }
    }

    emitLeafPatchSafe(node);
}
