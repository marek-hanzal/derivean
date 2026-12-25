#pragma once

struct SurfaceRoofVertex {
    int2 cell;
    float2 grid;
    float2 coarseChordOffset;
};

// A horizontal face has two base triangles, then optional vertical and horizontal edge splits.
// The roof, floor and ceiling all meet the same two segments on the fine side of a 2:1 interface.
SurfaceRoofVertex readSurfaceCellVertex(uint vertexIdentifier, int2 cell, int cellsPerSide, uint finerEdges) {
    const uint triangle = vertexIdentifier / 3u;
    const uint corner = vertexIdentifier % 3u;
    const bool extraTriangle = triangle >= 2u;
    const bool horizontal = triangle == 3u;
    const bool secondTriangle = extraTriangle ? (horizontal ? cell.y : cell.x) == cellsPerSide - 1 : triangle == 1u;

    // The first triangle starts at the northwest corner, the second at the southeast.
    // The first edge runs vertically on the chart; the last edge runs horizontally.
    const float2 first = float2(cell) + (secondTriangle ? 1.0 : 0.0);
    const float step = secondTriangle ? -1.0 : 1.0;
    const float2 second = first + float2(0.0, step);
    const float2 third = first + float2(step, 0.0);
    const int borderCell = secondTriangle ? cellsPerSide - 1 : 0;
    const uint verticalEdge = secondTriangle ? 2u : 1u;
    const uint horizontalEdge = secondTriangle ? 8u : 4u;
    const bool splitVertical = cell.x == borderCell && (finerEdges & verticalEdge) != 0u;
    const bool splitHorizontal = cell.y == borderCell && (finerEdges & horizontalEdge) != 0u;
    const float2 verticalOffset = float2(0.0, 0.5 * step);
    const float2 horizontalOffset = float2(0.5 * step, 0.0);
    const float2 verticalMidpoint = first + verticalOffset;
    const float2 horizontalMidpoint = first + horizontalOffset;

    if (!extraTriangle) {
        if (corner == 1u) return {cell, splitVertical ? verticalMidpoint : second, splitVertical ? verticalOffset : float2(0.0)};
        if (corner == 2u) return {cell, splitHorizontal ? horizontalMidpoint : third, splitHorizontal ? horizontalOffset : float2(0.0)};
        return {cell, first, float2(0.0)};
    }
    if (!horizontal && splitVertical) {
        if (corner == 0u) return {cell, verticalMidpoint, verticalOffset};
        return {cell, corner == 1u ? second : third, float2(0.0)};
    }
    if (horizontal && splitHorizontal) {
        if (corner == 0u) return {cell, horizontalMidpoint, horizontalOffset};
        if (corner == 1u && splitVertical) return {cell, verticalMidpoint, verticalOffset};
        return {cell, corner == 1u ? second : third, float2(0.0)};
    }
    return {cell, first, float2(0.0)};
}

int2 readSurfaceCellCoordinates(uint index, int cellsPerSide) {
    return int2(index % uint(cellsPerSide), index / uint(cellsPerSide));
}

// Full chunks reserve the extra triangles only along their perimeter.
SurfaceRoofVertex readSurfaceRoofVertex(uint vertexIdentifier, int cellsPerSide, uint finerEdges) {
    const uint baseCount = uint(6 * cellsPerSide * cellsPerSide);
    if (vertexIdentifier < baseCount) {
        const int2 cell = readSurfaceCellCoordinates(vertexIdentifier / 6u, cellsPerSide);
        return readSurfaceCellVertex(vertexIdentifier % 6u, cell, cellsPerSide, finerEdges);
    }
    const uint segment = (vertexIdentifier - baseCount) / 3u;
    const uint side = segment / uint(cellsPerSide);
    const int along = int(segment % uint(cellsPerSide));
    const int edge = (side & 1u) == 0u ? 0 : cellsPerSide - 1;
    const int2 cell = side < 2u ? int2(edge, along) : int2(along, edge);
    return readSurfaceCellVertex((side < 2u ? 6u : 9u) + vertexIdentifier % 3u, cell, cellsPerSide, finerEdges);
}

float3 projectChart(float2 chartMeters, float radiusMeters) {
    const float2 scaled = chartMeters / radiusMeters;
    const float squaredOffset = dot(scaled, scaled);
    const float length = sqrt(1.0 + squaredOffset);
    return float3(chartMeters.x / length, -radiusMeters * squaredOffset / (length * (1.0 + length)),
        chartMeters.y / length);
}

float3 projectElevatedRoof(float2 chart, float elevation, float radius) {
    return projectChart(chart, radius) + normalize(float3(chart.x / radius, 1.0, chart.y / radius)) * elevation;
}

// Angular-kink-gated van Leer (1974) harmonic slope limiter over a 3-point cardinal stencil (docs/credits.md).
// Bitwise identical to central differences below ~15.2 deg/cell and on planar steep slopes, while sharpening cliff
// lips and ridge crests without reading uninitialized diagonal ghost corners.
float evaluateEdgePreservingAxisSlope(float backwardElevation, float centerElevation, float forwardElevation,
                                      float inverseSpacing) {
    const float slopeBackward = (centerElevation - backwardElevation) * inverseSpacing;
    const float slopeForward = (forwardElevation - centerElevation) * inverseSpacing;
    const float slopeCentral = 0.5 * (slopeBackward + slopeForward);
    const float inverseBackwardLength = rsqrt(1.0 + slopeBackward * slopeBackward);
    const float inverseForwardLength = rsqrt(1.0 + slopeForward * slopeForward);
    const float cosineKink =
        (inverseBackwardLength * inverseForwardLength) +
        (slopeBackward * inverseBackwardLength) * (slopeForward * inverseForwardLength);
    const float angularKink = saturate(1.0 - cosineKink);
    const float kinkWeight = smoothstep(0.035, 0.20, angularKink);
    const float slopeProduct = slopeBackward * slopeForward;
    const float slopeSum = slopeBackward + slopeForward;
    const float slopeHarmonic = (slopeProduct > 0.0 && abs(slopeSum) > 1.0e-6) ? ((2.0 * slopeProduct) / slopeSum) : 0.0;
    return lerp(slopeCentral, slopeHarmonic, 0.55 * kinkWeight);
}

float3 computeSlopeNormalOnChart(float2 chart, float slopeEast, float slopeSouth, float radius) {
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = normalize(cross(eastTangent, outward));
    return normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
}

bool resolveHeightfieldStitchCorners(SurfaceRoofVertex roofVertex, int cellsPerChunkSide, uint coarseEdges,
    out int2 firstCorner, out int2 secondCorner) {
    const int2 gridCorner = int2(roofVertex.grid);
    const bool regularCorner = all(float2(gridCorner) == roofVertex.grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));
    if (!regularCorner) {
        const int2 cornerFirst = int2(round(roofVertex.grid - roofVertex.coarseChordOffset));
        const int2 cornerSecond = int2(round(roofVertex.grid + roofVertex.coarseChordOffset));
        firstCorner = min(cornerFirst, cornerSecond);
        secondCorner = max(cornerFirst, cornerSecond);
        return true;
    }
    if (stitchSouth || stitchEast) {
        const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
        firstCorner = gridCorner - delta;
        secondCorner = gridCorner + delta;
        return true;
    }
    firstCorner = gridCorner;
    secondCorner = gridCorner;
    return false;
}

// Radial 3D CDLOD vertex geomorphing weight in [0, 1] (Strugar 2009; docs/credits.md) matching UpdateSurfaceChunkStream's
// split radius R_split(2 * edge) = 32 + 8 * edge. Every vertex touching a coarser 2 * edge neighbor has distance >=
// R_split(2 * edge), guaranteeing morphFactor == 1.0 continuously along all LOD boundaries with zero creases or popping.
float evaluateSurfaceChunkMorphFactor(float2 vertexChartMeters, float chunkEdgeMeters,
                                      float2 observerChartMeters, float observerAltitudeMeters, bool morphEnabled) {
    if (!morphEnabled || chunkEdgeMeters >= 262144.0) {
        return 0.0;
    }
    const float2 deltaChartMeters = vertexChartMeters - observerChartMeters;
    const float distanceThreeDimensionalMeters =
        length(float3(deltaChartMeters.x, max(observerAltitudeMeters, 0.0), deltaChartMeters.y));
    const float morphEndMeters = 32.0 + 8.0 * chunkEdgeMeters;
    const float morphStartMeters = 0.68 * morphEndMeters;
    return smoothstep(morphStartMeters, morphEndMeters, distanceThreeDimensionalMeters);
}

// Maps any odd interior/border grid corner to its exact coarse parent edge endpoints matching buildSurfaceIndexGrid()'s
// SW-NE diagonal triangulation: (odd, odd) -> NE (x+1, y-1) and SW (x-1, y+1).
bool resolveOddGridMorphCorners(int2 gridCorner, out int2 firstCorner, out int2 secondCorner) {
    const bool oddEast = (gridCorner.x & 1) != 0;
    const bool oddSouth = (gridCorner.y & 1) != 0;
    if (oddEast && oddSouth) {
        firstCorner = int2(gridCorner.x + 1, gridCorner.y - 1);
        secondCorner = int2(gridCorner.x - 1, gridCorner.y + 1);
        return true;
    }
    if (oddEast) {
        firstCorner = int2(gridCorner.x - 1, gridCorner.y);
        secondCorner = int2(gridCorner.x + 1, gridCorner.y);
        return true;
    }
    if (oddSouth) {
        firstCorner = int2(gridCorner.x, gridCorner.y - 1);
        secondCorner = int2(gridCorner.x, gridCorner.y + 1);
        return true;
    }
    firstCorner = gridCorner;
    secondCorner = gridCorner;
    return false;
}

int2 resolveIndexedSkirtGridCorner(uint skirtVertexIndex, int verticesPerSide, int cellsPerChunkSide,
                                   out uint skirtSideOut) {
    skirtSideOut = skirtVertexIndex / uint(verticesPerSide);
    const int along = int(skirtVertexIndex % uint(verticesPerSide));
    if (skirtSideOut == 0u) return int2(0, along);
    if (skirtSideOut == 1u) return int2(cellsPerChunkSide, along);
    if (skirtSideOut == 2u) return int2(along, 0);
    return int2(along, cellsPerChunkSide);
}

void resolveTransitionSkirtVertex(uint skirtVertexIndex, int cellsPerChunkSide, out int2 gridCornerOut,
                                  out bool isSkirtBottomOut, out uint skirtSideOut) {
    const uint quadIndex = skirtVertexIndex / 6u;
    const uint cornerInQuad = skirtVertexIndex % 6u;
    const bool isSecond = cornerInQuad == 2u || cornerInQuad == 3u || cornerInQuad == 5u;
    isSkirtBottomOut = cornerInQuad == 1u || cornerInQuad == 4u || cornerInQuad == 5u;
    skirtSideOut = quadIndex / uint(cellsPerChunkSide);
    const int segment = int(quadIndex % uint(cellsPerChunkSide));
    if (skirtSideOut == 0u) {
        gridCornerOut = int2(0, isSecond ? (segment + 1) : segment);
    } else if (skirtSideOut == 1u) {
        gridCornerOut = int2(cellsPerChunkSide, isSecond ? segment : (segment + 1));
    } else if (skirtSideOut == 2u) {
        gridCornerOut = int2(isSecond ? segment : (segment + 1), 0);
    } else {
        gridCornerOut = int2(isSecond ? (segment + 1) : segment, cellsPerChunkSide);
    }
}
