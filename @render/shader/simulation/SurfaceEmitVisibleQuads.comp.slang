// Cohesive GPU surface frustum-culling, translated fine-footprint seam clipping with seam risers, and indirect quad emission shader (637 lines).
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
    float planetReferenceFluidDepthMeters;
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
    out float gpuMaterialIndexOut,
    out float quantizedOffsetOut
) {
    const uint clampedEast = uint(clamp(eastCell, 0, 511));
    const uint clampedNorth = uint(clamp(northCell, 0, 511));
    const uint flatIndex = domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
    const SurfaceCellState state = surfaceStates[flatIndex];

    const float depthMeters = max(state.depthMomentumTemperature.x, 1.0e-3);
    const float planetaryFluidOffsetMeters =
        (state.precisionAndThermodynamics.w > 0.0 && uniforms.planetReferenceFluidDepthMeters > 0.0)
            ? (state.precisionAndThermodynamics.w - uniforms.planetReferenceFluidDepthMeters)
            : 0.0;
    const float rawElevationOffset =
        state.substrateAndMaterial.x + planetaryFluidOffsetMeters + (depthMeters - referenceDepthMeters);
    const float quantizedOffset = floor(rawElevationOffset / verticalQuantizationMeters) * verticalQuantizationMeters;

    const float halfSpanMeters = 256.0 * cellSpacingMeters;
    const float centerEastMeters =
        (float(clampedEast) + 0.5) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderEastMeters[domainIndex];
    const float centerNorthMeters =
        (float(clampedNorth) + 0.5) * cellSpacingMeters - halfSpanMeters - uniforms.domainRemainderNorthMeters[domainIndex];

    temperatureKelvinOut = state.depthMomentumTemperature.w;
    gpuMaterialIndexOut = state.substrateAndMaterial.y;
    quantizedOffsetOut = quantizedOffset;
    return quantizedOffset - computeCurvatureDropMeters(centerEastMeters, centerNorthMeters, planetRadiusMeters);
}

float packFaceMaterialOcclusion(uint materialIndex, uint faceSlot, float ambientOcclusion) {
    const uint aoByte = uint(clamp(round(ambientOcclusion * 255.0), 0.0, 255.0));
    return float((materialIndex << 11u) | ((faceSlot & 7u) << 8u) | aoByte);
}

// Samples the minimum quantized curved surface height along the adjacent finer domain's east/west rim
// overlapping [segMinWorldSouth, segMaxWorldSouth] (at most 8 fine cells per coarse edge, #88).
float sampleFineEastWestRimMinHeight(
    uint fineDomain,
    uint fineEastIndex,
    float segMinWorldSouth,
    float segMaxWorldSouth,
    float planetRadiusMeters
) {
    const float fineSpacing = uniforms.domainSpacingsMeters[fineDomain];
    const float fineRefDepth = uniforms.domainReferenceDepthsMeters[fineDomain];
    const float fineQuant = uniforms.domainQuantizationMeters[fineDomain];
    const float fineHalfSpan = 256.0 * fineSpacing;
    const float fineRemNorth = uniforms.domainRemainderNorthMeters[fineDomain];

    const float segMinNorth = -segMaxWorldSouth;
    const float segMaxNorth = -segMinWorldSouth;
    const int fnMin = clamp(int(floor((segMinNorth + fineHalfSpan + fineRemNorth) / fineSpacing + 1.0e-4)), 0, 511);
    const int fnMax = max(
        fnMin,
        clamp(int(ceil((segMaxNorth + fineHalfSpan + fineRemNorth) / fineSpacing - 1.0e-4)) - 1, 0, 511)
    );

    float minHeight = 1.0e30;
    float ignoredTemp = 0.0;
    float ignoredMat = 0.0;
    float ignoredQuantOffset = 0.0;
    for (int fn = fnMin; fn <= fnMax; ++fn) {
        const float h = computeQuantizedCurvedHeight(
            fineDomain, int(fineEastIndex), fn, fineSpacing, fineRefDepth, fineQuant,
            planetRadiusMeters, ignoredTemp, ignoredMat, ignoredQuantOffset
        );
        minHeight = min(minHeight, h);
    }
    return minHeight;
}

// Samples the minimum quantized curved surface height along the adjacent finer domain's north/south rim
// overlapping [segMinEast, segMaxEast] (at most 8 fine cells per coarse edge, #88).
float sampleFineNorthSouthRimMinHeight(
    uint fineDomain,
    uint fineNorthIndex,
    float segMinEast,
    float segMaxEast,
    float planetRadiusMeters
) {
    const float fineSpacing = uniforms.domainSpacingsMeters[fineDomain];
    const float fineRefDepth = uniforms.domainReferenceDepthsMeters[fineDomain];
    const float fineQuant = uniforms.domainQuantizationMeters[fineDomain];
    const float fineHalfSpan = 256.0 * fineSpacing;
    const float fineRemEast = uniforms.domainRemainderEastMeters[fineDomain];

    const int feMin = clamp(int(floor((segMinEast + fineHalfSpan + fineRemEast) / fineSpacing + 1.0e-4)), 0, 511);
    const int feMax = max(
        feMin,
        clamp(int(ceil((segMaxEast + fineHalfSpan + fineRemEast) / fineSpacing - 1.0e-4)) - 1, 0, 511)
    );

    float minHeight = 1.0e30;
    float ignoredTemp = 0.0;
    float ignoredMat = 0.0;
    float ignoredQuantOffset = 0.0;
    for (int fe = feMin; fe <= feMax; ++fe) {
        const float h = computeQuantizedCurvedHeight(
            fineDomain, fe, int(fineNorthIndex), fineSpacing, fineRefDepth, fineQuant,
            planetRadiusMeters, ignoredTemp, ignoredMat, ignoredQuantOffset
        );
        minHeight = min(minHeight, h);
    }
    return minHeight;
}

// Samples the adjacent coarser domain's quantized curved surface height immediately outside a fine domain rim (#88).
float sampleCoarseOuterNeighborHeight(
    uint coarseDomain,
    float worldEastMeters,
    float worldNorthMeters,
    float planetRadiusMeters
) {
    const float coarseSpacing = uniforms.domainSpacingsMeters[coarseDomain];
    const float coarseRefDepth = uniforms.domainReferenceDepthsMeters[coarseDomain];
    const float coarseQuant = uniforms.domainQuantizationMeters[coarseDomain];
    const float coarseHalfSpan = 256.0 * coarseSpacing;
    const int ce = clamp(
        int(floor((worldEastMeters + coarseHalfSpan + uniforms.domainRemainderEastMeters[coarseDomain]) / coarseSpacing)),
        0,
        511
    );
    const int cn = clamp(
        int(floor((worldNorthMeters + coarseHalfSpan + uniforms.domainRemainderNorthMeters[coarseDomain]) / coarseSpacing)),
        0,
        511
    );
    float ignoredTemp = 0.0;
    float ignoredMat = 0.0;
    float ignoredQuantOffset = 0.0;
    return computeQuantizedCurvedHeight(
        coarseDomain, ce, cn, coarseSpacing, coarseRefDepth, coarseQuant,
        planetRadiusMeters, ignoredTemp, ignoredMat, ignoredQuantOffset
    );
}

struct PieceWallDecisions {
    bool emitEast;
    bool emitWest;
    bool emitNorth;
    bool emitSouth;
    float4 eastBounds;
    float4 westBounds;
    float4 northBounds;
    float4 southBounds;
    float eastBottom;
    float westBottom;
    float northBottom;
    float southBottom;
};

// GPU-driven frustum + back-face + exposed-riser culling across all 1,048,576 columns (Gribb & Hartmann 2001).
// Clips coarse cells against the actual translated finer domain footprint and emits vertical risers along both
// ordinary coarse edges and clipped seam edges so walking reanchors never open top-down or side-on holes (#88).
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

    float fineMinEast = 0.0;
    float fineMaxEast = 0.0;
    float fineMinWorldSouth = 0.0;
    float fineMaxWorldSouth = 0.0;
    const uint fineDomain = (domainIndex > 0u) ? (domainIndex - 1u) : 0u;

    if (domainIndex == 0u) {
        visiblePieces[0] = float4(minimumEastMeters, minimumWorldSouthMeters, cellSpacingMeters, cellSpacingMeters);
        pieceCount = 1u;
    } else {
        const float fineHalfSpan = 256.0 * uniforms.domainSpacingsMeters[fineDomain];
        fineMinEast = -fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        fineMaxEast = fineHalfSpan - uniforms.domainRemainderEastMeters[fineDomain];
        const float fineMinNorth = -fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        const float fineMaxNorth = fineHalfSpan - uniforms.domainRemainderNorthMeters[fineDomain];
        fineMinWorldSouth = -fineMaxNorth;
        fineMaxWorldSouth = -fineMinNorth;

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

    // Stage 1 fast reject against purely vertical frustum planes (|plane.y| <= 1e-5) whose test is
    // strictly independent of column elevation or riser depth — zero false culls for arbitrarily tall walls (#88).
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = uniforms.frustumPlanes[planeIndex];
        if (abs(plane.y) <= 1.0e-5) {
            const float px = (plane.x >= 0.0) ? maximumEastMeters : minimumEastMeters;
            const float pz = (plane.z >= 0.0) ? maximumWorldSouthMeters : minimumWorldSouthMeters;
            if (plane.x * px + plane.z * pz + plane.w < -1.0e-4) {
                return;
            }
        }
    }

    float temperatureKelvin = 2250.0;
    float gpuMaterialIndex = 83.0;
    float centerQuantizedOffset = 0.0;
    const float surfaceElevationMeters = computeQuantizedCurvedHeight(
        domainIndex, int(eastCell), int(northCell), cellSpacingMeters, referenceDepthMeters,
        verticalQuantizationMeters, planetRadiusMeters, temperatureKelvin, gpuMaterialIndex, centerQuantizedOffset
    );

    const float centerEastMeters = minimumEastMeters + 0.5 * cellSpacingMeters;
    const float centerNorthMeters = minimumNorthMeters + 0.5 * cellSpacingMeters;

    float ignoredTemperature = 0.0;
    float ignoredMaterialIndex = 0.0;
    float eastNeighborQuantOffset = centerQuantizedOffset;
    float westNeighborQuantOffset = centerQuantizedOffset;
    float northNeighborQuantOffset = centerQuantizedOffset;
    float southNeighborQuantOffset = centerQuantizedOffset;
    float eastNeighborHeight = (eastCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) + 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex, eastNeighborQuantOffset)
        : (surfaceElevationMeters - sealDropMeters);
    float westNeighborHeight = (eastCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell) - 1, int(northCell), cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex, westNeighborQuantOffset)
        : (surfaceElevationMeters - sealDropMeters);
    float northNeighborHeight = (northCell + 1u < kDomainDimension)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) + 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex, northNeighborQuantOffset)
        : (surfaceElevationMeters - sealDropMeters);
    float southNeighborHeight = (northCell > 0u)
        ? computeQuantizedCurvedHeight(domainIndex, int(eastCell), int(northCell) - 1, cellSpacingMeters, referenceDepthMeters, verticalQuantizationMeters, planetRadiusMeters, ignoredTemperature, ignoredMaterialIndex, southNeighborQuantOffset)
        : (surfaceElevationMeters - sealDropMeters);

    // Ensure outer rims of finer domains extend risers all the way down to a lower adjacent coarse neighbor (#88).
    if (domainIndex < 3u) {
        const uint coarseDomain = domainIndex + 1u;
        if (eastCell + 1u == kDomainDimension) {
            eastNeighborHeight = min(
                eastNeighborHeight,
                sampleCoarseOuterNeighborHeight(coarseDomain, maximumEastMeters + 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            );
        }
        if (eastCell == 0u) {
            westNeighborHeight = min(
                westNeighborHeight,
                sampleCoarseOuterNeighborHeight(coarseDomain, minimumEastMeters - 0.5 * cellSpacingMeters, centerNorthMeters, planetRadiusMeters)
            );
        }
        if (northCell + 1u == kDomainDimension) {
            northNeighborHeight = min(
                northNeighborHeight,
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, maximumNorthMeters + 0.5 * cellSpacingMeters, planetRadiusMeters)
            );
        }
        if (northCell == 0u) {
            southNeighborHeight = min(
                southNeighborHeight,
                sampleCoarseOuterNeighborHeight(coarseDomain, centerEastMeters, minimumNorthMeters - 0.5 * cellSpacingMeters, planetRadiusMeters)
            );
        }
    }

    const float3 cameraPosition = uniforms.cameraPositionAndPlanetRadius.xyz;
    PieceWallDecisions decisions[4];
    uint emittedQuadCount = 0u;
    float columnMinHeightMeters = surfaceElevationMeters;
    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const float pieceMinEast = piece.x;
        const float pieceMinSouth = piece.y;
        const float pieceMaxEast = piece.x + piece.z;
        const float pieceMaxSouth = piece.y + piece.w;

        PieceWallDecisions d;
        d.emitEast = false;
        d.emitWest = false;
        d.emitNorth = false;
        d.emitSouth = false;
        d.eastBounds = piece;
        d.westBounds = piece;
        d.northBounds = piece;
        d.southBounds = piece;
        d.eastBottom = surfaceElevationMeters;
        d.westBottom = surfaceElevationMeters;
        d.northBottom = surfaceElevationMeters;
        d.southBottom = surfaceElevationMeters;

        const float seamMinSouth = max(pieceMinSouth, fineMinWorldSouth);
        const float seamMaxSouth = min(pieceMaxSouth, fineMaxWorldSouth);
        const float seamMinEast = max(pieceMinEast, fineMinEast);
        const float seamMaxEast = min(pieceMaxEast, fineMaxEast);

        // East wall (+X at pieceMaxEast)
        if (cameraPosition.x > pieceMaxEast) {
            const bool onCoarseEdge = (pieceMaxEast >= maximumEastMeters - clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMaxEast - fineMinEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
            if (onCoarseEdge) {
                float bottom = eastNeighborHeight;
                if (onFineSeam) {
                    bottom = min(bottom, sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters));
                }
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitEast = true;
                    d.eastBounds = piece;
                    d.eastBottom = bottom;
                }
            } else if (onFineSeam) {
                const float bottom = sampleFineEastWestRimMinHeight(fineDomain, 0u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitEast = true;
                    d.eastBounds = float4(pieceMinEast, seamMinSouth, piece.z, seamMaxSouth - seamMinSouth);
                    d.eastBottom = bottom;
                }
            }
        }

        // West wall (-X at pieceMinEast)
        if (cameraPosition.x < pieceMinEast) {
            const bool onCoarseEdge = (pieceMinEast <= minimumEastMeters + clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMinEast - fineMaxEast) <= clipEpsilon) && (seamMaxSouth > seamMinSouth + clipEpsilon);
            if (onCoarseEdge) {
                float bottom = westNeighborHeight;
                if (onFineSeam) {
                    bottom = min(bottom, sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters));
                }
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitWest = true;
                    d.westBounds = piece;
                    d.westBottom = bottom;
                }
            } else if (onFineSeam) {
                const float bottom = sampleFineEastWestRimMinHeight(fineDomain, 511u, seamMinSouth, seamMaxSouth, planetRadiusMeters);
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitWest = true;
                    d.westBounds = float4(pieceMinEast, seamMinSouth, piece.z, seamMaxSouth - seamMinSouth);
                    d.westBottom = bottom;
                }
            }
        }

        // North wall (-Z at pieceMinSouth)
        if (cameraPosition.z < pieceMinSouth) {
            const bool onCoarseEdge = (pieceMinSouth <= minimumWorldSouthMeters + clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMinSouth - fineMaxWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
            if (onCoarseEdge) {
                float bottom = northNeighborHeight;
                if (onFineSeam) {
                    bottom = min(bottom, sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters));
                }
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitNorth = true;
                    d.northBounds = piece;
                    d.northBottom = bottom;
                }
            } else if (onFineSeam) {
                const float bottom = sampleFineNorthSouthRimMinHeight(fineDomain, 0u, seamMinEast, seamMaxEast, planetRadiusMeters);
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitNorth = true;
                    d.northBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast - seamMinEast, piece.w);
                    d.northBottom = bottom;
                }
            }
        }

        // South wall (+Z at pieceMaxSouth)
        if (cameraPosition.z > pieceMaxSouth) {
            const bool onCoarseEdge = (pieceMaxSouth >= maximumWorldSouthMeters - clipEpsilon);
            const bool onFineSeam =
                (domainIndex > 0u) && (abs(pieceMaxSouth - fineMinWorldSouth) <= clipEpsilon) && (seamMaxEast > seamMinEast + clipEpsilon);
            if (onCoarseEdge) {
                float bottom = southNeighborHeight;
                if (onFineSeam) {
                    bottom = min(bottom, sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters));
                }
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitSouth = true;
                    d.southBounds = piece;
                    d.southBottom = bottom;
                }
            } else if (onFineSeam) {
                const float bottom = sampleFineNorthSouthRimMinHeight(fineDomain, 511u, seamMinEast, seamMaxEast, planetRadiusMeters);
                if (surfaceElevationMeters > bottom + 1.0e-4) {
                    d.emitSouth = true;
                    d.southBounds = float4(seamMinEast, pieceMinSouth, seamMaxEast - seamMinEast, piece.w);
                    d.southBottom = bottom;
                }
            }
        }

        decisions[pieceIndex] = d;
        emittedQuadCount += 1u;
        if (d.emitEast) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, d.eastBottom);
        }
        if (d.emitWest) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, d.westBottom);
        }
        if (d.emitNorth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, d.northBottom);
        }
        if (d.emitSouth) {
            emittedQuadCount += 1u;
            columnMinHeightMeters = min(columnMinHeightMeters, d.southBottom);
        }
    }

    // Stage 2 exact 3D AABB frustum test enclosing the column top and every emitted vertical riser down to
    // the actual opposite-domain or neighbor wall foot (#88).
    const float3 columnAabbMin = float3(minimumEastMeters, columnMinHeightMeters, minimumWorldSouthMeters);
    const float3 columnAabbMax = float3(maximumEastMeters, surfaceElevationMeters, maximumWorldSouthMeters);
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = uniforms.frustumPlanes[planeIndex];
        const float3 positiveCorner = float3(
            (plane.x >= 0.0) ? columnAabbMax.x : columnAabbMin.x,
            (plane.y >= 0.0) ? columnAabbMax.y : columnAabbMin.y,
            (plane.z >= 0.0) ? columnAabbMax.z : columnAabbMin.z
        );
        if (dot(plane.xyz, positiveCorner) + plane.w < -1.0e-4) {
            return;
        }
    }

    uint baseVertexOffset = 0u;
    InterlockedAdd(indirectDrawCommandWords[0], emittedQuadCount * 6u, baseVertexOffset);
    uint writeQuadIndex = baseVertexOffset / 6u;
    if (writeQuadIndex + emittedQuadCount > uniforms.maximumQuadCapacity) {
        return;
    }

    const uint materialIndex = min(uint(gpuMaterialIndex + 0.5), 127u);
    // Compute top ambient occlusion from true local relief steps (excluding global planetary curvature drop)
    // so curved D2/D3 domains never darken artificially or form cardinal-axis cross stripes against the horizon (#107).
    const float raisedNeighborCount =
        (eastNeighborQuantOffset > centerQuantizedOffset + 0.002 ? 1.0 : 0.0) +
        (westNeighborQuantOffset > centerQuantizedOffset + 0.002 ? 1.0 : 0.0) +
        (northNeighborQuantOffset > centerQuantizedOffset + 0.002 ? 1.0 : 0.0) +
        (southNeighborQuantOffset > centerQuantizedOffset + 0.002 ? 1.0 : 0.0);
    const float topAo = 1.0 - 0.08 * raisedNeighborCount;

    for (uint pieceIndex = 0u; pieceIndex < pieceCount; ++pieceIndex) {
        const float4 piece = visiblePieces[pieceIndex];
        const PieceWallDecisions d = decisions[pieceIndex];

        SurfaceRenderQuad topQuad;
        topQuad.boundsAndExtents = piece;
        topQuad.heightsThermalMeta = float4(
            surfaceElevationMeters,
            surfaceElevationMeters,
            temperatureKelvin,
            packFaceMaterialOcclusion(materialIndex, 0u, topAo)
        );
        visibleQuads[writeQuadIndex++] = topQuad;

        if (d.emitEast) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.eastBounds;
            sideQuad.heightsThermalMeta = float4(
                d.eastBottom,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 1u, 0.94)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitWest) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.westBounds;
            sideQuad.heightsThermalMeta = float4(
                d.westBottom,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 2u, 0.92)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitNorth) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.northBounds;
            sideQuad.heightsThermalMeta = float4(
                d.northBottom,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 3u, 0.93)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
        if (d.emitSouth) {
            SurfaceRenderQuad sideQuad;
            sideQuad.boundsAndExtents = d.southBounds;
            sideQuad.heightsThermalMeta = float4(
                d.southBottom,
                surfaceElevationMeters,
                temperatureKelvin,
                packFaceMaterialOcclusion(materialIndex, 4u, 0.95)
            );
            visibleQuads[writeQuadIndex++] = sideQuad;
        }
    }
}
