#pragma once

// The crosshair uses the same curved, shared corners as the D0 liquid mesh.
// The grid cell that supplied the face still owns all sampled column properties.
bool probeUsesDetailedLiquidTop(uint domainIndex, SurfaceCellState column) {
    if (domainIndex != 0u || column.depthMomentumTemperature.x <= 0.0 ||
        computeMobileLiquidFraction(column.enthalpyAndRates.w) <= 0.0) {
        return false;
    }
    const uint materialIndex = min(uint(column.substrateAndMaterial.y + 0.5), 127u);
    return materialTable[materialIndex].phaseThermalAndOptical.z >= 0.5;
}

float2 projectDetailedLiquidSample(int2 cell, float elevationMeters) {
    const float spacingMeters = uniforms.domainSpacingsMeters[0];
    const float2 shiftMeters = float2(uniforms.domainRemainderEastMeters.x, uniforms.domainRemainderNorthMeters.x);
    const float2 centerMeters = (float2(cell) + 0.5) * spacingMeters - 256.0 * spacingMeters - shiftMeters;
    return float2(
        elevationMeters,
        elevationMeters - computeCurvatureDropMeters(centerMeters.x, centerMeters.y, uniforms.rayOriginMeters.w)
    );
}

float2 readDetailedLiquidSample(int2 cell) {
    const int2 clampedCell = clamp(cell, 0, int(kDomainDimension) - 1);
    SurfaceCellState unusedColumn;
    const float elevationMeters = evaluateCellRawSurfaceDynamics(0u, clampedCell.x, clampedCell.y, unusedColumn).x;
    return projectDetailedLiquidSample(clampedCell, elevationMeters);
}

float sampleDetailedLiquidCorner(
    float2 southwest, float2 southeast, float2 northwest, float2 northeast,
    float owningCurvedHeightMeters, float cliffThresholdMeters
) {
    if (canShareSurfaceCorner(float4(southwest.x, southeast.x, northwest.x, northeast.x), cliffThresholdMeters)) {
        return averageSharedSurfaceCornerHeightMeters(float4(southwest.y, southeast.y, northwest.y, northeast.y));
    }
    return owningCurvedHeightMeters;
}

float4 readDetailedLiquidTopHeights(int2 cell, float owningElevationMeters) {
    const float thresholdMeters = computeSurfaceCliffThresholdMeters(uniforms.domainSpacingsMeters.x);
    const float2 center = projectDetailedLiquidSample(cell, owningElevationMeters);
    const float2 southwest = readDetailedLiquidSample(cell + int2(-1, -1));
    const float2 south = readDetailedLiquidSample(cell + int2(0, -1));
    const float2 southeast = readDetailedLiquidSample(cell + int2(1, -1));
    const float2 west = readDetailedLiquidSample(cell + int2(-1, 0));
    const float2 east = readDetailedLiquidSample(cell + int2(1, 0));
    const float2 northwest = readDetailedLiquidSample(cell + int2(-1, 1));
    const float2 north = readDetailedLiquidSample(cell + int2(0, 1));
    const float2 northeast = readDetailedLiquidSample(cell + int2(1, 1));
    return float4(
        sampleDetailedLiquidCorner(southwest, south, west, center, center.y, thresholdMeters),
        sampleDetailedLiquidCorner(south, southeast, center, east, center.y, thresholdMeters),
        sampleDetailedLiquidCorner(center, east, north, northeast, center.y, thresholdMeters),
        sampleDetailedLiquidCorner(west, center, northwest, north, center.y, thresholdMeters)
    );
}

float detailedLiquidTopHeightMeters(float4 cornerHeightsMeters, float2 cellFraction) {
    return cornerHeightsMeters.x + dot(surfaceTriangleHeightDeltasMeters(cornerHeightsMeters, cellFraction), cellFraction);
}

bool intersectDetailedLiquidTop(
    float3 startPoint, float3 endPoint, float2 startFraction, float2 endFraction,
    float4 cornerHeightsMeters, float startingSide, out float hitFraction
) {
    const float startClearance = startingSide * (
        startPoint.z - detailedLiquidTopHeightMeters(cornerHeightsMeters, startFraction)
    );
    hitFraction = 0.0;
    if (startClearance <= 0.0) {
        return true;
    }

    // The top face has two planes. Clearance is affine within each triangle, so the first
    // crossing is bracketed by the ray entry, the shared diagonal, or the ray exit.
    const float startDiagonal = startFraction.x - startFraction.y;
    const float endDiagonal = endFraction.x - endFraction.y;
    float lowerFraction = 0.0;
    float lowerClearance = startClearance;
    if (startDiagonal * endDiagonal < 0.0) {
        const float diagonalFraction = startDiagonal / (startDiagonal - endDiagonal);
        const float diagonalClearance = startingSide * (
            lerp(startPoint.z, endPoint.z, diagonalFraction) -
            detailedLiquidTopHeightMeters(cornerHeightsMeters, lerp(startFraction, endFraction, diagonalFraction))
        );
        if (diagonalClearance <= 0.0) {
            hitFraction = diagonalFraction * (startClearance / (startClearance - diagonalClearance));
            return true;
        }
        lowerFraction = diagonalFraction;
        lowerClearance = diagonalClearance;
    }

    const float endClearance = startingSide * (
        endPoint.z - detailedLiquidTopHeightMeters(cornerHeightsMeters, endFraction)
    );
    if (endClearance > 0.0) {
        return false;
    }
    hitFraction = lerp(lowerFraction, 1.0, lowerClearance / (lowerClearance - endClearance));
    return true;
}

float readDetailedLiquidTopHeightAtPoint(float2 positionMeters, float owningElevationMeters) {
    const float2 cellCoordinate = computeSurfaceCellCoordinate(0u, positionMeters);
    const int2 cell = clamp(int2(floor(cellCoordinate)), 0, int(kDomainDimension) - 1);
    const float4 cornerHeightsMeters = readDetailedLiquidTopHeights(cell, owningElevationMeters);
    return detailedLiquidTopHeightMeters(cornerHeightsMeters, saturate(cellCoordinate - float2(cell)));
}
