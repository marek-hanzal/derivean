// Cohesive GPU surface frustum-culling, translated fine-footprint seam clipping, and indirect quad emission shader (320 lines).
struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

// Compact 32-byte GPU render quad emitted exclusively for frustum-visible, exposed faces.
// boundsAndExtents stores (minEast, minWorldSouth, extentEast, extentSouth) for exact seam clipping (#88).
// heightsThermalMeta.w packs ((materialIndex << 11) | (faceSlot << 8) | aoByte) losslessly in FP32 (18 bits).
struct SurfaceRenderQuad {
    float4 boundsAndExtents;
    float4 heightsThermalMeta;
};

struct SurfaceCullUniforms {
    float4 frustumPlanes[6];
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainQuantizationMeters;
    float4 domainSealDropsMeters;
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
    float4 cameraPositionAndPlanetRadius;
    uint maximumQuadCapacity;
    uint reservedPadding0;
    uint reservedPadding1;
    uint reservedPadding2;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceCullUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawCommandWords : register(u1, space1);
#else
ConstantBuffer<SurfaceCullUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<SurfaceRenderQuad> visibleQuads;
RWStructuredBuffer<uint> indirectDrawCommandWords;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

float computeCurvatureDropMeters(float centerEastMeters, float centerNorthMeters, float planetRadiusMeters) {
    const float distanceSquaredMeters = centerEastMeters * centerEastMeters + centerNorthMeters * centerNorthMeters;
    return (distanceSquaredMeters / (2.0 * planetRadiusMeters)) *
           (1.0 - distanceSquaredMeters / (12.0 * planetRadiusMeters * planetRadiusMeters));
}

float computeQuantizedCurvedHeight(
    uint domainIndex,
    int eastCell,
    int northCell,
    float cellSpacingMeters,
    float referenceDepthMeters,
    float verticalQuantizationMeters,
    float planetRadiusMeters,
    out float temperatureKelvinOut,
    out float gpuMaterialIndexOut
) {
    const uint clampedEast = uint(clamp(eastCell, 0, 511));
    const uint clampedNorth = uint(clamp(northCell, 0, 511));
    const uint flatIndex = domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
    const SurfaceCellState state = surfaceStates[flatIndex];

    const float depthMeters = max(state.depthMomentumTemperature.x, 1.0e-3);
    const float rawElevationOffset = state.substrateAndMaterial.x + depthMeters - referenceDepthMeters;
    const float quantizedOffset = floor(rawElevationOffset / verticalQuantizationMeters) * verticalQuantizationMeters;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float centerEastMeters =
        (float(clampedEast) + 0.5) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float centerNorthMeters =
        (float(clampedNorth) + 0.5) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];

    temperatureKelvinOut = state.depthMomentumTemperature.w;
    gpuMaterialIndexOut = state.substrateAndMaterial.y;
    return quantizedOffset - computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);
}

float packFaceMaterialOcclusion(uint materialIndex, uint faceSlot, float ambientOcclusion) {
    const uint aoByte = uint(clamp(round(ambientOcclusion * 255.0), 0.0, 255.0));
    return float((materialIndex << 11u) | ((faceSlot & 7u) << 8u) | aoByte);
}

// GPU-driven frustum + back-face + exposed-riser culling across all 1,048,576 columns (Gribb & Hartmann 2001).
// Clips coarse cells against the actual translated finer domain footprint so walking reanchors never open holes (#88).
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastCell = dispatchThreadIdentifier.x;
    const uint northCell = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastCell >= kDomainDimension || northCell >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const float cellSpacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float verticalQuantizationMeters = uniforms.domainQuantizationMeters[domainIndex];
    const float sealDropMeters = uniforms.domainSealDropsMeters[domainIndex];
    const float planetRadiusMeters = uniforms.cameraPositionAndPlanetRadius.w;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float minimumEastMeters =
        float(eastCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float maximumEastMeters = minimumEastMeters + cellSpacingMeters;
    const float minimumNorthMeters =
        float(northCell) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];
    const float maximumNorthMeters = minimumNorthMeters + cellSpacingMeters;
    const float minimumWorldSouthMeters = -maximumNorthMeters;
    const float maximumWorldSouthMeters = -minimumNorthMeters;

    const float clipEpsilon = 1.0e-5;
    float4 visiblePieces[4] = {
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
        float4(0.0, 0.0, 0.0, 0.0),
    };
    uint pieceCount = 0u;

    if (domainIndex == 0u) {
        visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, cellSpacingMeters);
        pieceCount = 1u;
    } else {
        const uint fineDomain = domainIndex - 1u;
        const float fineHalfSpan = 256.0 * uniforms.domainSpacingsMeters[fineDomain];
        const float fineMinEast = -fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        const float fineMaxEast = fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        const float fineMinNorth = -fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        const float fineMaxNorth = fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        const float fineMinWorldSouth = -fineMaxNorth;
        const float fineMaxWorldSouth = -fineMinNorth;

        const float overlapMinEast = max(minimumEastMeters, fineMinEast);
        const float overlapMaxEast = min(maximumEastMeters, fineMaxEast);
        const float overlapMinSouth = max(minimumWorldSouthMeters, fineMinWorldSouth);
        const float overlapMaxSouth = min(maximumWorldSouthMeters, fineMaxWorldSouth);

        if (overlapMinEast >= overlapMaxEast - clipEpsilon || overlapMinSouth >= overlapMaxSouth - clipEpsilon) {
            visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, cellSpacingMeters);
            pieceCount = 1u;
        } else if (overlapMinEast <= minimumEastMeters + clipEpsilon &&
                   overlapMaxEast >= maximumEastMeters - clipEpsilon &&
                   overlapMinSouth <= minimumWorldSouthMeters + clipEpsilon &&
                   overlapMaxSouth >= maximumWorldSouthMeters - clipEpsilon) {
            return;
        } else {
            if (overlapMinEast > minimumEastMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    minimumEastMeters,
                    minimumWorldSouthMeters,
                    overlapMinEast - minimumEastMeters,
                    maximumWorldSouthMeters - minimumWorldSouthMeters
                );
            }
            if (maximumEastMeters > overlapMaxEast + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMaxEast,
                    minimumWorldSouthMeters,
                    maximumEastMeters - overlapMaxEast,
                    maximumWorldSouthMeters - minimumWorldSouthMeters
                );
            }
            if (overlapMinSouth > minimumWorldSouthMeters + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    minimumWorldSouthMeters,
                    overlapMaxEast - overlapMinEast,
                    overlapMinSouth - minimumWorldSouthMeters
                );
            }
            if (maximumWorldSouthMeters > overlapMaxSouth + clipEpsilon) {
                visiblePieces[pieceCount++] = float4(
                    overlapMinEast,
                    overlapMaxSouth,
                    overlapMaxEast - overlapMinEast,
                    maximumWorldSouthMeters - overlapMaxSouth
                );
            }
            if (pieceCount == 0u) {
                return;
            }
        }
    }

    const float centerEastMeters = minimumEastMeters + 0.5 * cellSpacingMeters;
    const float centerNorthMeters = minimumNorthMeters + 0.5 * cellSpacingMeters;
    const float approximateHeightMeters = -computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);
    const float3 boundingSphereCenter = float3(centerEastMeters, approximateHeightMeters, -centerNorthMeters);
    const float boundingSphereRadius = cellSpacingMeters * 0.9 + 6.0;

    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = uniforms.frustumPlanes[planeIndex];
        if (dot(plane.xyz, boundingSphereCenter) + plane.w < -boundingSphereRadius) {
            return;
        }
    }

    float temperatureKelvin = 2250.0;
    float gpuMaterialIndex = 83.0;
    const float surfaceElevationMeters = computeQuantizedCurvedHeight(
        domainIndex, int(eastCell), int(northCell), cellSpacingMeters, referenceDepthMeters,
        verticalQuantizationMeters, planetRadiusMeters, temperatureKelvin, gpuMaterialIndex
    );

    float ignoredTemperature = 0.0;
    float ignoredMaterialIndex = 0.0;
    const float eastNeighborHeight = (eastCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) + 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex)
        : (surfaceElevationMeters - sealDropMeters);
    const float westNeighborHeight = (eastCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) - 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex)
        : (surfaceElevationMeters - sealDropMeters);
    const float northNeighborHeight = (northCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex)
        : (surfaceElevationMeters - sealDropMeters);
    const float southNeighborHeight = (northCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex)
        : (surfaceElevationMeters - sealDropMeters);

    const float3 cameraPosition = uniforms.cameraPositionAndPlanetRadius.xyz;
    const bool emitEastWall = (surfaceElevationMeters > eastNeighborHeight + 1.0e-4) && (cameraPosition.x > maximumEastMeters);
    const bool emitWestWall = (surfaceElevationMeters > westNeighborHeight + 1.0e-4) && (cameraPosition.x < minimumEastMeters);
    const bool emitNorthWall = (surfaceElevationMeters > northNeighborHeight + 1.0e-4) && (cameraPosition.z < minimumWorldSouthMeters);
    const bool emitSouthWall = (surfaceElevationMeters > southNeighborHeight + 1.0e-4) && (cameraPosition.z > maximumWorldSouthMeters);

    uint emittedQuadCount = 0u;
    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const float pieceMaxEast = piece.x + piece.z;
        const float pieceMaxSouth = piece.y + piece.w;
        emittedQuadCount += 1u;
        if (emitEastWall && pieceMaxEast >= maximumEastMeters - clipEpsilon) emittedQuadCount += 1u;
        if (emitWestWall && piece.x <= minimumEastMeters + clipEpsilon) emittedQuadCount += 1u;
        if (emitNorthWall && piece.y <= minimumWorldSouthMeters + clipEpsilon) emittedQuadCount += 1u;
        if (emitSouthWall && pieceMaxSouth >= maximumWorldSouthMeters - clipEpsilon) emittedQuadCount += 1u;
    }

    uint baseVertexOffset = 0u;
    InterlockedAdd(indirectDrawCommandWords[0], emittedQuadCount * 6u, baseVertexOffset);
    uint writeQuadIndex = baseVertexOffset / 6u;
    if (writeQuadIndex + emittedQuadCount > uniforms.maximumQuadCapacity) {
        return;
    }

    const uint materialIndex = min(uint(gpuMaterialIndex + 0.5), 127u);
    const float raisedNeighborCount =
        (eastNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (westNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (northNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0) +
        (southNeighborHeight > surfaceElevationMeters + 0.002 ? 1.0 : 0.0);
    const float topAo = 1.0 - 0.08 * raisedNeighborCount;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const float pieceMaxEast = piece.x + piece.z;
        const float pieceMaxSouth = piece.y + piece.w;

        SurfaceRenderQuad topQuad;
        topQuad.boundsAndExtents = piece;
        topQuad.heightsThermalMeta = float4(
            surfaceElevationMeters,
            surfaceElevationMeters,
            temperatureKelvin,
            packFaceMaterialOcclusion(materialIndex, 0u, topAo)
        );
        visibleQuads[writeQuadIndex++] = topQuad;

        if (emitEastWall && pieceMaxEast >= maximumEastMeters - clipEpsilon) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = piece;
            sideQuad.heightsThermalMeta = float4(
                eastNeighborHeight,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 1u, 0.94)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (emitWestWall && piece.x <= minimumEastMeters + clipEpsilon) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = piece;
            sideQuad.heightsThermalMeta = float4(
                westNeighborHeight,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 2u, 0.92)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (emitNorthWall && piece.y <= minimumWorldSouthMeters + clipEpsilon) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = piece;
            sideQuad.heightsThermalMeta = float4(
                northNeighborHeight,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 3u, 0.93)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (emitSouthWall && pieceMaxSouth >= maximumWorldSouthMeters - clipEpsilon) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = piece;
            sideQuad.heightsThermalMeta = float4(
                southNeighborHeight,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 4u, 0.95)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
    }
}
