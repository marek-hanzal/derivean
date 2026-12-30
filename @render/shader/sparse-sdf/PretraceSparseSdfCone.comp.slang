// Band A Pass 1a: 1/4-resolution (4x4 pixel block) conservative cone-sphere-tracing pre-pass (pure texture, zero
// VolumeStack linked). Marches 16x fewer threads with exact half-diagonal cone clearance (1.60 * sqrt(|dx|^2+|dy|^2),
// L <= 1.25), coarse-ring escalation on cone growth, and bottom-up empty-air skips so full-res Raymarch starts close
// to surfaces with an 8x8 px silhouette guard band and zero missed silhouettes.
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler3D sparseSdfBrickAtlas : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
WTexture2D<float> conePretraceStartTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
Sampler3D sparseSdfBrickAtlas;
Texture3D<uint> sparseSdfIndirectionClipmap;
WTexture2D<float> conePretraceStartTexture;
#endif

bool areOverlappedBricksEmptyAir(SparseSdfGridUniforms grid, Texture3D<uint> indirectionClipmap, uint ringIndex,
                                 int3 baseBrickCoordinate, int3 closeFaceOffset) {
    int3 ringOrigin;
    uint3 ringDimensions;
    float unusedBrickEdgeMeters;
    fetchSparseSdfRingDescriptor(grid, ringIndex, ringOrigin, ringDimensions, unusedBrickEdgeMeters);
    const int zSliceBase = int(ringIndex * grid.atlasGridDimensionsAndReserved.w);
    const int stepCountX = closeFaceOffset.x != 0 ? 2 : 1;
    const int stepCountY = closeFaceOffset.y != 0 ? 2 : 1;
    const int stepCountZ = closeFaceOffset.z != 0 ? 2 : 1;
    [loop]
    for (int indexZ = 0; indexZ < stepCountZ; ++indexZ) {
        const int offsetZ = indexZ == 0 ? 0 : closeFaceOffset.z;
        [loop]
        for (int indexY = 0; indexY < stepCountY; ++indexY) {
            const int offsetY = indexY == 0 ? 0 : closeFaceOffset.y;
            [loop]
            for (int indexX = 0; indexX < stepCountX; ++indexX) {
                const int offsetX = indexX == 0 ? 0 : closeFaceOffset.x;
                if ((offsetX | offsetY | offsetZ) == 0) {
                    continue;
                }
                const int3 neighborBrick = baseBrickCoordinate + int3(offsetX, offsetY, offsetZ);
                const int3 localNeighbor = neighborBrick - ringOrigin;
                if (localNeighbor.x < 0 || localNeighbor.y < 0 || localNeighbor.z < 0 ||
                    localNeighbor.x >= int(ringDimensions.x) || localNeighbor.y >= int(ringDimensions.y) ||
                    localNeighbor.z >= int(ringDimensions.z)) {
                    return false;
                }
                const int3 wrapped = wrapSparseSdfIndirectionCoordinatePowerOfTwo(neighborBrick, ringIndex);
                const uint neighborSlot =
                    indirectionClipmap.Load(int4(wrapped.x, wrapped.y, wrapped.z + zSliceBase, 0));
                if (neighborSlot != sparseSdfBrickEmptyAirSentinel) {
                    return false;
                }
            }
        }
    }
    return true;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const uint2 pretraceExtent = (viewportExtent + uint2(3u, 3u)) >> 2u;
    if (threadIdentifier.x >= pretraceExtent.x || threadIdentifier.y >= pretraceExtent.y) {
        return;
    }
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u) {
        conePretraceStartTexture.Store(threadIdentifier.xy, 0.0);
        return;
    }

    const uint2 blockCenterLocal = min(threadIdentifier.xy * 4u + uint2(2u, 2u), viewportExtent - uint2(1u, 1u));
    const uint2 pixelCoordinate = blockCenterLocal + cameraFrame.targetAndViewportDimensions.zw;
    VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    // Shift from pixel (4*bx+2.5, 4*by+2.5) to exact geometric center (4*bx+2.0, 4*by+2.0) of the 4x4 pixel block.
    rayFrame.centerRay -= 0.5 * (rayFrame.rayDerivativeX + rayFrame.rayDerivativeY);

    float3 rayOriginChartMeters;
    float3 rayDirectionChartUnit;
    computeBandAChartRayOriginAndDirection(rayFrame, surfaceUniforms.eyeMetersAndRadius, rayOriginChartMeters,
                                           rayDirectionChartUnit);

    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float3 inverseRayDirection = computeSafeInverseRayDirection(rayDirectionChartUnit);

    float startDistanceMeters = nearPlaneMeters;
    float maximumRayDistanceMeters = 0.0;
    if (!computeBandACylinderAndSlabRayBounds(gridUniforms, rayOriginChartMeters, rayDirectionChartUnit,
                                              inverseRayDirection, nearPlaneMeters, farPlaneMeters, farPlaneMeters,
                                              startDistanceMeters, maximumRayDistanceMeters)) {
        conePretraceStartTexture.Store(threadIdentifier.xy, sparseSdfConePretraceMissDistanceMeters);
        return;
    }

    // Exact 4x4 pixel-center half-diagonal is 1.5 * sqrt(|dx|^2 + |dy|^2); 1.60x covers full 4x4 corners + margin!
    const float rayLengthMeters = max(length(rayFrame.centerRay), 1.0e-4);
    const float pixelDiagonalMeters =
        sqrt(dot(rayFrame.rayDerivativeX, rayFrame.rayDerivativeX) +
             dot(rayFrame.rayDerivativeY, rayFrame.rayDerivativeY));
    const float tileConeSinHalfAngle = 1.60 * pixelDiagonalMeters / rayLengthMeters;

    float rayDistanceMeters = startDistanceMeters;
    float previousSignedDistanceMeters = 0.0;
    float safeStartDistanceMeters = sparseSdfConePretraceMissDistanceMeters;
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();

    [loop]
    for (uint stepIndex = 0u; stepIndex < 64u && rayDistanceMeters < maximumRayDistanceMeters; ++stepIndex) {
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * rayDistanceMeters;
        const float coneRadiusMeters = rayDistanceMeters * tileConeSinHalfAngle;
        uint naturalRing = 0u;
        uint candidateRing =
            stepIndex == 0u
                ? resolveFirstCandidateSparseSdfRing(gridUniforms, samplePoint)
                : resolveHierarchicalOpenAirCandidateRing(gridUniforms, samplePoint, previousSignedDistanceMeters,
                                                          naturalRing);
        if (stepIndex == 0u) {
            naturalRing = candidateRing;
        }
        // Escalate ring automatically when coneRadius grows past 0.35 * brickEdge so empty bricks never stall.
        if (coneRadiusMeters > 1.40) {
            candidateRing = max(candidateRing, 3u);
        } else if (coneRadiusMeters > 0.70) {
            candidateRing = max(candidateRing, 2u);
        } else if (coneRadiusMeters > 0.35) {
            candidateRing = max(candidateRing, 1u);
        }

        const SparseSdfRingQuery query = sampleSparseSdfBrickPoolFastNoBorderBlend(
            gridUniforms, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, samplePoint, candidateRing,
            indirectionCache);
        if (!query.valid || query.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel ||
            query.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
            safeStartDistanceMeters = max(startDistanceMeters, rayDistanceMeters - coneRadiusMeters - 0.85);
            break;
        }
        if (query.slotIndex == sparseSdfBrickEmptyAirSentinel) {
            uint emptyRingIndex = query.ringIndex;
            int3 emptyBrickCoordinate = query.brickCoordinate;
            float emptyBrickEdgeMeters = query.brickEdgeMeters;
            const float slabExitMeters = computeEmptyAirSkipDistanceAndBrickMeters(
                gridUniforms, sparseSdfIndirectionClipmap, samplePoint, rayDirectionChartUnit, inverseRayDirection,
                query, emptyRingIndex, emptyBrickCoordinate, emptyBrickEdgeMeters);
            const float3 brickMinimum = float3(emptyBrickCoordinate) * emptyBrickEdgeMeters;
            const float3 brickMaximum =
                brickMinimum + float3(emptyBrickEdgeMeters, emptyBrickEdgeMeters, emptyBrickEdgeMeters);
            const float3 distanceToMinimum = samplePoint - brickMinimum;
            const float3 distanceToMaximum = brickMaximum - samplePoint;
            const float3 faceClearance = min(distanceToMinimum, distanceToMaximum);
            const float minimumFaceClearanceMeters = min(faceClearance.x, min(faceClearance.y, faceClearance.z));
            if (minimumFaceClearanceMeters < coneRadiusMeters) {
                const int3 closeFaceOffset = int3(
                    distanceToMinimum.x < coneRadiusMeters ? -1 : (distanceToMaximum.x < coneRadiusMeters ? 1 : 0),
                    distanceToMinimum.y < coneRadiusMeters ? -1 : (distanceToMaximum.y < coneRadiusMeters ? 1 : 0),
                    distanceToMinimum.z < coneRadiusMeters ? -1 : (distanceToMaximum.z < coneRadiusMeters ? 1 : 0));
                if (coneRadiusMeters >= emptyBrickEdgeMeters * 0.49 ||
                    !areOverlappedBricksEmptyAir(gridUniforms, sparseSdfIndirectionClipmap, emptyRingIndex,
                                                 emptyBrickCoordinate, closeFaceOffset)) {
                    safeStartDistanceMeters = max(startDistanceMeters, rayDistanceMeters - coneRadiusMeters - 0.85);
                    break;
                }
            }
            previousSignedDistanceMeters = max(emptyBrickEdgeMeters * 0.5, 0.5);
            rayDistanceMeters += max(slabExitMeters - coneRadiusMeters, 0.25);
            continue;
        }

        const float signedDistanceMeters = query.signedDistanceMeters;
        const float safetyMarginMeters = max(query.voxelSizeMeters * 0.75, 0.12);
        const float conservativeClearanceMeters = signedDistanceMeters * 0.80 - coneRadiusMeters - safetyMarginMeters;
        if (conservativeClearanceMeters <= 0.0) {
            safeStartDistanceMeters =
                max(startDistanceMeters, rayDistanceMeters - coneRadiusMeters - max(query.voxelSizeMeters * 0.85, 0.16));
            break;
        }
        previousSignedDistanceMeters = signedDistanceMeters;
        const float advanceMeters = (candidateRing > naturalRing)
                                        ? min(conservativeClearanceMeters * 0.92,
                                              max(signedDistanceMeters - query.voxelSizeMeters * 0.65, 0.16))
                                        : (conservativeClearanceMeters * 0.92);
        rayDistanceMeters += max(advanceMeters, max(query.voxelSizeMeters * 0.45, 0.14));
    }

    if (safeStartDistanceMeters >= sparseSdfConePretraceMissDistanceMeters * 0.5 &&
        rayDistanceMeters < maximumRayDistanceMeters) {
        safeStartDistanceMeters =
            max(startDistanceMeters, rayDistanceMeters - rayDistanceMeters * tileConeSinHalfAngle - 0.35);
    }
    conePretraceStartTexture.Store(threadIdentifier.xy, safeStartDistanceMeters);
}
