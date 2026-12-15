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
