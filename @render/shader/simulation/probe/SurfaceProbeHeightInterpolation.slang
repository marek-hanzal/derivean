#pragma once

float computeSurfaceCliffThresholdMeters(float spacingMeters) {
    return max(2.0, 2.0 * spacingMeters);
}

SurfaceHeightPatch readSurfaceHeightPatch(uint domainIndex, float2 cellCoordinate, float2 cellDynamics) {
    SurfaceHeightPatch patch;
    patch.minimumCell = int2(0, 0);
    patch.cornerHeightsMeters = float4(cellDynamics.x);
    patch.cornerRatesMetersPerSecond = float4(cellDynamics.y);
    patch.interpolatesCellCenters = false;
    if (domainIndex > 0u) {
        patch.minimumCell = clamp(int2(floor(cellCoordinate - 0.5)), 0, 511);
        const int2 maximumCell = min(patch.minimumCell + 1, 511);
        SurfaceCellState cornerState;
        const float2 southWestDynamics = evaluateCellRawSurfaceDynamics(
            domainIndex, patch.minimumCell.x, patch.minimumCell.y, cornerState
        );
        const float2 southEastDynamics = evaluateCellRawSurfaceDynamics(
            domainIndex, maximumCell.x, patch.minimumCell.y, cornerState
        );
        const float2 northWestDynamics = evaluateCellRawSurfaceDynamics(
            domainIndex, patch.minimumCell.x, maximumCell.y, cornerState
        );
        const float2 northEastDynamics = evaluateCellRawSurfaceDynamics(
            domainIndex, maximumCell.x, maximumCell.y, cornerState
        );
        const float minimumHeight = min(min(southWestDynamics.x, southEastDynamics.x), min(northWestDynamics.x, northEastDynamics.x));
        const float maximumHeight = max(max(southWestDynamics.x, southEastDynamics.x), max(northWestDynamics.x, northEastDynamics.x));
        if (maximumHeight - minimumHeight <= computeSurfaceCliffThresholdMeters(uniforms.domainSpacingsMeters[domainIndex])) {
            patch.cornerHeightsMeters = float4(southWestDynamics.x, southEastDynamics.x, northWestDynamics.x, northEastDynamics.x);
            patch.cornerRatesMetersPerSecond = float4(
                southWestDynamics.y, southEastDynamics.y, northWestDynamics.y, northEastDynamics.y
            );
            patch.interpolatesCellCenters = true;
        }
    }
    return patch;
}

float2 computeSurfaceHeightPatchFraction(SurfaceHeightPatch patch, float2 cellCoordinate) {
    return saturate(cellCoordinate - 0.5 - float2(patch.minimumCell));
}

float interpolateSurfaceProbePatch(float4 cornerValues, float2 fraction) {
    return lerp(
        lerp(cornerValues.x, cornerValues.y, fraction.x),
        lerp(cornerValues.z, cornerValues.w, fraction.x),
        fraction.y
    );
}

float2 computeSurfaceCellCoordinate(uint domainIndex, float2 positionMeters) {
    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float2 remainderMeters = float2(
        uniforms.domainRemainderEastMeters[domainIndex], uniforms.domainRemainderNorthMeters[domainIndex]
    );
    return (positionMeters + remainderMeters + 256.0 * spacingMeters) / spacingMeters;
}

SurfaceHeightPatch readSurfaceHeightPatchAtPoint(
    float2 positionMeters,
    out SurfaceCellState cellState,
    out uint domainIndex,
    out float2 fraction
) {
    domainIndex = selectDomainForOffset(positionMeters.x, positionMeters.y);
    const float2 cellCoordinate = computeSurfaceCellCoordinate(domainIndex, positionMeters);
    const int2 cell = int2(floor(cellCoordinate));
    const float2 cellDynamics = evaluateCellRawSurfaceDynamics(domainIndex, cell.x, cell.y, cellState);
    const SurfaceHeightPatch patch = readSurfaceHeightPatch(domainIndex, cellCoordinate, cellDynamics);
    fraction = computeSurfaceHeightPatchFraction(patch, cellCoordinate);
    return patch;
}

float2 evaluateCurvedSurfaceDynamics(float2 positionMeters, out SurfaceCellState sampledState) {
    uint sampledDomain;
    float2 fraction;
    const SurfaceHeightPatch patch = readSurfaceHeightPatchAtPoint(positionMeters, sampledState, sampledDomain, fraction);
    const float curvatureDropMeters = computeCurvatureDropMeters(
        positionMeters.x, positionMeters.y, uniforms.rayOriginMeters.w
    );
    return float2(
        interpolateSurfaceProbePatch(patch.cornerHeightsMeters, fraction) - curvatureDropMeters,
        interpolateSurfaceProbePatch(patch.cornerRatesMetersPerSecond, fraction)
    );
}
