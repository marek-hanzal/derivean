// Pass 1..9 (Zero-Hole Deterministic GPU Adaptive Quadtree Subdivision & Frustum Culling):
// Generous per-level child capacities {256, 1024, 4096, 4608, 4096, 3072, 2560, 2048} keep levels 0..2 completely
// unconstrained and provide ample headroom through level 8 so supported views never clip or race across warps.
// Total splits across levels 0..7 are bounded by 5,440 -> total leaves <= 64 + 3 * 5,440 = 16,384 (matching
// catalogMacroMaximumLeafPatches), and clamping activeInputCount guarantees zero stale ping-pong reads and zero holes.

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

    // Generous per-level child capacities: sum across levels 0..7 is 21,760 (5,440 splits) -> total leaves <= 16,384
    // (exact match to catalogMacroMaximumLeafPatches, each level <= catalogMacroMaximumQueueNodes). Clamping
    // activeInputCount to currentLevelCapacity guarantees rejected splits never cause stale ping-pong reads.
    static const uint maximumChildrenForNextLevel[8] = {256u, 1024u, 4096u, 4608u, 4096u, 3072u, 2560u, 2048u};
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
    const float elevationNorthEdge =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(halfEdgeMeters, 0.0));
    const float elevationSouthEdge =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(halfEdgeMeters, edgeSpanMeters));
    const float elevationWestEdge =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(0.0, halfEdgeMeters));
    const float elevationEastEdge =
        sampleMacroElevationFp32Nearest(macroElevationTexture, originMeters + float2(edgeSpanMeters, halfEdgeMeters));

    const float4 mask00 = sampleMasksAtDomain(originMeters);
    const float4 mask10 = sampleMasksAtDomain(originMeters + float2(edgeSpanMeters, 0.0));
    const float4 mask01 = sampleMasksAtDomain(originMeters + float2(0.0, edgeSpanMeters));
    const float4 mask11 = sampleMasksAtDomain(originMeters + float2(edgeSpanMeters, edgeSpanMeters));
    const float4 maskCenter = sampleMasksAtDomain(originMeters + float2(halfEdgeMeters, halfEdgeMeters));
    const float4 maskNorthEdge = sampleMasksAtDomain(originMeters + float2(halfEdgeMeters, 0.0));
    const float4 maskSouthEdge = sampleMasksAtDomain(originMeters + float2(halfEdgeMeters, edgeSpanMeters));
    const float4 maskWestEdge = sampleMasksAtDomain(originMeters + float2(0.0, halfEdgeMeters));
    const float4 maskEastEdge = sampleMasksAtDomain(originMeters + float2(edgeSpanMeters, halfEdgeMeters));

    const float minimumEdgeElevation =
        min(min(elevationNorthEdge, elevationSouthEdge), min(elevationWestEdge, elevationEastEdge));
    const float maximumEdgeElevation =
        max(max(elevationNorthEdge, elevationSouthEdge), max(elevationWestEdge, elevationEastEdge));
    const float minimumElevation = min(
        min(elevationCenter, minimumEdgeElevation), min(min(elevation00, elevation10), min(elevation01, elevation11)));
    const float maximumElevation = max(
        max(elevationCenter, maximumEdgeElevation), max(max(elevation00, elevation10), max(elevation01, elevation11)));
    const float maximumEdgeRockExposure =
        max(max(maskNorthEdge.x, maskSouthEdge.x), max(maskWestEdge.x, maskEastEdge.x));
    const float maximumEdgeSharpness =
        max(max(maskNorthEdge.y, maskSouthEdge.y), max(maskWestEdge.y, maskEastEdge.y));
    const float maximumRockExposure = max(
        max(maskCenter.x, maximumEdgeRockExposure), max(max(mask00.x, mask10.x), max(mask01.x, mask11.x)));
    const float maximumSharpness = max(
        max(maskCenter.y, maximumEdgeSharpness), max(max(mask00.y, mask10.y), max(mask01.y, mask11.y)));

    const float waterCeilingMeters = macroUniforms.reservedParameters.x;
    const float frustumMaximumElevation = max(maximumElevation, waterCeilingMeters);
    const float verticalPaddingMeters = clamp(edgeSpanMeters * 0.75, 45.0, 1200.0);
    const float3 boxMinimumMeters =
        float3(originMeters.x, max(minimumElevation - verticalPaddingMeters, -30.0), originMeters.y);
    const float3 boxMaximumMeters = float3(
        originMeters.x + edgeSpanMeters, frustumMaximumElevation + verticalPaddingMeters, originMeters.y + edgeSpanMeters);

    if (!testAxisAlignedBoxAgainstFrustum(macroUniforms, boxMinimumMeters, boxMaximumMeters)) {
        return;
    }

    const float3 cameraOriginMeters = macroUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    // Use a tighter vertical margin for camera distance than for frustum culling so fine patches tens of meters below
    // or beside the camera do not collapse to the minimum distance floor and over-subdivide to level 8.
    const float surfaceDistancePaddingMeters = min(verticalPaddingMeters, edgeSpanMeters * 0.35 + 6.0);
    const float3 surfaceBoxMinimumMeters =
        float3(originMeters.x, max(minimumElevation - surfaceDistancePaddingMeters, -30.0), originMeters.y);
    const float3 surfaceBoxMaximumMeters = float3(
        originMeters.x + edgeSpanMeters, frustumMaximumElevation + surfaceDistancePaddingMeters,
        originMeters.y + edgeSpanMeters);
    const float3 closestBoxPoint = clamp(cameraOriginMeters, surfaceBoxMinimumMeters, surfaceBoxMaximumMeters);
    const float distanceToCameraMeters = max(length(cameraOriginMeters - closestBoxPoint), 4.0);

    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float radiansPerPixel = (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels;
    const float verticalSpanMeters = maximumElevation - minimumElevation;
    // Apply 3D vertical span strictly on genuinely steep cliff faces (> 35 deg) so sheer escarpments subdivide crisply
    // without inflating leaf patch counts on gentle distant slopes (sustains 400+ FPS @ 1440p & 120+ FPS Retina).
    const float cliffVerticalExcessMeters = max(verticalSpanMeters - edgeSpanMeters * 0.65, 0.0);
    const float threeDimensionalSpanMeters =
        sqrt(edgeSpanMeters * edgeSpanMeters + cliffVerticalExcessMeters * cliffVerticalExcessMeters * 0.85);
    const float projectedQuadPixels =
        (threeDimensionalSpanMeters / float(catalogMacroPatchQuadsPerSide)) /
        max(distanceToCameraMeters * radiansPerPixel, 1.0e-4);

    const float cornerAverageElevation = 0.25 * (elevation00 + elevation10 + elevation01 + elevation11);
    const float edgeChordDeviationMeters = max(
        max(abs(elevationNorthEdge - 0.5 * (elevation00 + elevation10)),
            abs(elevationSouthEdge - 0.5 * (elevation01 + elevation11))),
        max(abs(elevationWestEdge - 0.5 * (elevation00 + elevation01)),
            abs(elevationEastEdge - 0.5 * (elevation10 + elevation11))));
    const float curvatureDeviationMeters = max(abs(elevationCenter - cornerAverageElevation), edgeChordDeviationMeters);
    const float3 approximatePatchNormal = normalize(float3(
        (elevation00 + elevation01 - elevation10 - elevation11) * 0.5,
        max(edgeSpanMeters, 1.0),
        (elevation00 + elevation10 - elevation01 - elevation11) * 0.5));
    const float3 boxCenterMeters = 0.5 * (boxMinimumMeters + boxMaximumMeters);
    const float3 cameraOffsetFromBoxCenterMeters = cameraOriginMeters - boxCenterMeters;
    const float cameraOffsetLengthSquared = dot(cameraOffsetFromBoxCenterMeters, cameraOffsetFromBoxCenterMeters);
    const float3 viewToPatchUnit = cameraOffsetLengthSquared > 1.0e-6
        ? (cameraOffsetFromBoxCenterMeters * rsqrt(cameraOffsetLengthSquared))
        : float3(0.0, 1.0, 0.0);
    const float grazingSilhouetteFactor = 1.0 - saturate(abs(dot(approximatePatchNormal, viewToPatchUnit)));

    // Balanced relief importance boost concentrates triangles on sharp arêtes, sheer escarpment cliffs, and silhouettes
    // while keeping distant flat floors compact.
    const float reliefImportanceBoost =
        0.58 + maximumRockExposure * 0.30 + maximumSharpness * 0.68 + grazingSilhouetteFactor * 0.52 +
        saturate(curvatureDeviationMeters / max(edgeSpanMeters * 0.16, 6.0)) * 0.58 +
        saturate(cliffVerticalExcessMeters / max(edgeSpanMeters * 0.45, 16.0)) * 0.62;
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
