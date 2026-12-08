#pragma once

// Samples the minimum continuous curved surface height along the adjacent finer domain's east/west rim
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
    for (int fn = fnMin; fn <= fnMax; ++fn) {
        const SampledColumnPoint p = sampleColumnPoint(
            fineDomain, int(fineEastIndex), fn, fineSpacing, fineRefDepth, fineQuant, planetRadiusMeters
        );
        minHeight = min(minHeight, min(p.continuousCurvedHeight, p.quantizedCurvedHeight));
    }
    return minHeight;
}

// Samples the minimum continuous curved surface height along the adjacent finer domain's north/south rim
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
    for (int fe = feMin; fe <= feMax; ++fe) {
        const SampledColumnPoint p = sampleColumnPoint(
            fineDomain, fe, int(fineNorthIndex), fineSpacing, fineRefDepth, fineQuant, planetRadiusMeters
        );
        minHeight = min(minHeight, min(p.continuousCurvedHeight, p.quantizedCurvedHeight));
    }
    return minHeight;
}

// Samples the adjacent coarser domain's curved surface height immediately outside a fine domain rim (#88).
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
    const SampledColumnPoint p = sampleColumnPoint(
        coarseDomain, ce, cn, coarseSpacing, coarseRefDepth, coarseQuant, planetRadiusMeters
    );
    return min(p.continuousCurvedHeight, p.quantizedCurvedHeight);
}

float bilerpQuad(float sw, float se, float ne, float nw, float u, float v) {
    // Preserve exact bit-identical endpoints at u/v in {0, 1} so adjacent smooth quads never suffer
    // 1-ULP FMA pinholes at shared vertices (#108).
    const float south = (u <= 0.0) ? sw : ((u >= 1.0) ? se : lerp(sw, se, u));
    const float north = (u <= 0.0) ? nw : ((u >= 1.0) ? ne : lerp(nw, ne, u));
    return (v <= 0.0) ? south : ((v >= 1.0) ? north : lerp(south, north, v));
}

float2 resolveMixedSurfaceWallBottom(
    SampledColumnPoint adjacentColumn,
    float2 sharedHeights,
    bool2 hasCliff,
    float2 morphWeights,
    float2 wallTop
) {
    // At a true cliff the adjoining surface uses its own height. Otherwise its two edge
    // endpoints are the same shared corners already sampled for this quad.
    const float2 adjoiningContinuousHeights = float2(
        hasCliff.x ? adjacentColumn.continuousCurvedHeight : sharedHeights.x,
        hasCliff.y ? adjacentColumn.continuousCurvedHeight : sharedHeights.y
    );
    const float2 adjoiningTop = adjacentColumn.usesRigidBlocks
        ? lerp(adjacentColumn.quantizedCurvedHeight, adjoiningContinuousHeights, morphWeights)
        : adjoiningContinuousHeights;
    return min(adjoiningTop, wallTop);
}
