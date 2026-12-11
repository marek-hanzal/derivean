#pragma once

struct SurfaceRoofVertex {
    int2 cell;
    float2 grid;
    float2 coarseChordOffset;
};

// Emit two triangles per column, plus one triangle per outer edge that meets a finer tile.
// Both sides of a 2:1 interface then share the same two segments in the rasterizer.
SurfaceRoofVertex readSurfaceRoofVertex(uint vertexIdentifier, int cellsPerSide, uint finerEdges) {
    const uint triangle = vertexIdentifier / 3u;
    const uint corner = vertexIdentifier % 3u;
    const uint roofTriangleCount = uint(2 * cellsPerSide * cellsPerSide);
    const bool extraTriangle = triangle >= roofTriangleCount;
    const uint outerEdgeSegment = extraTriangle ? triangle - roofTriangleCount : 0u;
    const uint outerSide = outerEdgeSegment / uint(cellsPerSide);
    const int outerCell = int(outerEdgeSegment % uint(cellsPerSide));
    const bool secondTriangle = extraTriangle ? (outerSide & 1u) != 0u : (triangle & 1u) != 0u;
    const uint roofCell = triangle / 2u;
    int2 cell = int2(roofCell % uint(cellsPerSide), roofCell / uint(cellsPerSide));
    if (extraTriangle) {
        const int maximumCellIndex = cellsPerSide - 1;
        const int2 perimeterCells[4] = {int2(0, outerCell), int2(maximumCellIndex, outerCell),
            int2(outerCell, 0), int2(outerCell, maximumCellIndex)};
        cell = perimeterCells[outerSide];
    }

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
    if ((outerSide & 2u) == 0u && splitVertical) {
        if (corner == 0u) return {cell, verticalMidpoint, verticalOffset};
        return {cell, corner == 1u ? second : third, float2(0.0)};
    }
    if ((outerSide & 2u) != 0u && splitHorizontal) {
        if (corner == 0u) return {cell, horizontalMidpoint, horizontalOffset};
        if (corner == 1u && splitVertical) return {cell, verticalMidpoint, verticalOffset};
        return {cell, corner == 1u ? second : third, float2(0.0)};
    }
    return {cell, first, float2(0.0)};
}
