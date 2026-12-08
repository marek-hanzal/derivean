#pragma once

float computeDomainZeroSurfaceElevationOffsetMeters(SurfaceCellState cellState) {
    const float planetReferenceDepthMeters = uniforms.playerPositionAndPadding.z;
    return computeLocalSurfaceColumnElevationMeters(
        0u, cellState.substrateAndMaterial.x, cellState.depthMomentumTemperature.x,
        uniforms.domainReferenceDepthsMeters[0], cellState.precisionAndThermodynamics.w, planetReferenceDepthMeters
    );
}

void evaluateFineObstacleAndSurfaceHeights(
    int2 domainColumn,
    float2 columnCenterMeters,
    out float outSolidHeightMeters,
    out float outSurfaceHeightMeters
) {
    // Use the D0 voxel index directly. Outside D0, sample the coarser domains at the same patch center.
    SurfaceCellState cellState;
    if (all(domainColumn >= int2(0)) && all(domainColumn < int2(kDomainDimension))) {
        cellState = surfaceStates[uint(domainColumn.y) * kDomainDimension + uint(domainColumn.x)];
        outSurfaceHeightMeters = computeDomainZeroSurfaceElevationOffsetMeters(cellState) -
            computeCurvatureDropMeters(columnCenterMeters.x, columnCenterMeters.y, uniforms.rayOriginMeters.w);
    } else {
        outSurfaceHeightMeters = evaluateCurvedSurfaceDynamics(columnCenterMeters, cellState).x;
    }
    outSolidHeightMeters = outSurfaceHeightMeters - computeProbeLiquidDepthMeters(cellState);
}

// Exact conservative max-pool over EVERY D0 (0.125 m) and D1 (1.0 m) cell intersecting the 1.0 m x 1.0 m
// coarse collision cell so both single-voxel solid cliffs (#110) and dynamic liquid wave crests (#127)
// are captured in a single hoisted cell-state fetch pass (curvature drop varies by < 1.3 um across a 1 m
// cell inside +/-16 m and is hoisted outside the inner loop, #127 Pass 2).
void evaluateCoarseMaxObstacleAndSurfaceHeights(
    float cellMinimumEastMeters,
    float cellMinimumNorthMeters,
    out float outMaximumSolidHeightMeters,
    out float outMaximumSurfaceHeightMeters,
    out float outLiquidDepthAtMaximumSurfaceMeters
) {
    float maximumRawSolidOffsetMeters = -1.0e9;
    float maximumRawSurfaceOffsetMeters = -1.0e9;
    float depthAtMaximumSurfaceMeters = 0.0;
    bool containsWetColumn = false;
    bool containsDryColumn = false;
    const float cellMaximumEastMeters = cellMinimumEastMeters + kCoarsePatchSpacingMeters;
    const float cellMaximumNorthMeters = cellMinimumNorthMeters + kCoarsePatchSpacingMeters;
    const float cellCenterEastMeters = cellMinimumEastMeters + 0.5 * kCoarsePatchSpacingMeters;
    const float cellCenterNorthMeters = cellMinimumNorthMeters + 0.5 * kCoarsePatchSpacingMeters;
    const float coarseCellCurvatureDropMeters =
        computeCurvatureDropMeters(cellCenterEastMeters, cellCenterNorthMeters, uniforms.rayOriginMeters.w);
    const float planetReferenceDepth = uniforms.playerPositionAndPadding.z;

    const float domain0Spacing = uniforms.domainSpacingsMeters[0];
    const float domain0HalfSpan = 256.0 * domain0Spacing;
    const float domain0MinimumShiftedEast = cellMinimumEastMeters + uniforms.domainRemainderEastMeters[0];
    const float domain0MaximumShiftedEast = cellMaximumEastMeters + uniforms.domainRemainderEastMeters[0];
    const float domain0MinimumShiftedNorth = cellMinimumNorthMeters + uniforms.domainRemainderNorthMeters[0];
    const float domain0MaximumShiftedNorth = cellMaximumNorthMeters + uniforms.domainRemainderNorthMeters[0];

    const bool overlapsDomain0 =
        (domain0MaximumShiftedEast > -domain0HalfSpan) && (domain0MinimumShiftedEast < domain0HalfSpan) &&
        (domain0MaximumShiftedNorth > -domain0HalfSpan) && (domain0MinimumShiftedNorth < domain0HalfSpan);
    const bool fullyInsideDomain0 =
        (domain0MinimumShiftedEast >= -domain0HalfSpan) && (domain0MaximumShiftedEast <= domain0HalfSpan) &&
        (domain0MinimumShiftedNorth >= -domain0HalfSpan) && (domain0MaximumShiftedNorth <= domain0HalfSpan);

    if (overlapsDomain0) {
        const float domain0ReferenceDepth = uniforms.domainReferenceDepthsMeters[0];
        const int eastBegin = clamp(int(floor((domain0MinimumShiftedEast + domain0HalfSpan) / domain0Spacing)), 0, 511);
        const int eastEnd = clamp(int(floor((domain0MaximumShiftedEast + domain0HalfSpan - 1.0e-5) / domain0Spacing)), 0, 511);
        const int northBegin = clamp(int(floor((domain0MinimumShiftedNorth + domain0HalfSpan) / domain0Spacing)), 0, 511);
        const int northEnd = clamp(int(floor((domain0MaximumShiftedNorth + domain0HalfSpan - 1.0e-5) / domain0Spacing)), 0, 511);
        for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
            const uint rowBase = uint(northCell) * kDomainDimension;
            for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
                const SurfaceCellState cellState = surfaceStates[rowBase + uint(eastCell)];
                const float rawSurfaceOffsetMeters = computeLocalSurfaceColumnElevationMeters(
                    0u, cellState.substrateAndMaterial.x, cellState.depthMomentumTemperature.x,
                    domain0ReferenceDepth, cellState.precisionAndThermodynamics.w, planetReferenceDepth
                );
                const float rawSolidOffsetMeters = rawSurfaceOffsetMeters - computeProbeLiquidDepthMeters(cellState);
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);

                const float mobileDepthMeters = rawSurfaceOffsetMeters - rawSolidOffsetMeters;
                const bool wetColumn = mobileDepthMeters > 0.05;
                containsWetColumn = containsWetColumn || wetColumn;
                containsDryColumn = containsDryColumn || !wetColumn;
                if (rawSurfaceOffsetMeters == maximumRawSurfaceOffsetMeters) {
                    depthAtMaximumSurfaceMeters = mobileDepthMeters;
                }
            }
        }
    }

    if (!fullyInsideDomain0) {
        const float domain1Spacing = uniforms.domainSpacingsMeters[1];
        const float domain1HalfSpan = 256.0 * domain1Spacing;
        const float domain1ReferenceDepth = uniforms.domainReferenceDepthsMeters[1];
        const float domain1MinimumShiftedEast = cellMinimumEastMeters + uniforms.domainRemainderEastMeters[1];
        const float domain1MaximumShiftedEast = cellMaximumEastMeters + uniforms.domainRemainderEastMeters[1];
        const float domain1MinimumShiftedNorth = cellMinimumNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const float domain1MaximumShiftedNorth = cellMaximumNorthMeters + uniforms.domainRemainderNorthMeters[1];
        const int eastBegin = clamp(int(floor((domain1MinimumShiftedEast + domain1HalfSpan) / domain1Spacing)), 0, 511);
        const int eastEnd = clamp(int(floor((domain1MaximumShiftedEast + domain1HalfSpan - 1.0e-5) / domain1Spacing)), 0, 511);
        const int northBegin = clamp(int(floor((domain1MinimumShiftedNorth + domain1HalfSpan) / domain1Spacing)), 0, 511);
        const int northEnd = clamp(int(floor((domain1MaximumShiftedNorth + domain1HalfSpan - 1.0e-5) / domain1Spacing)), 0, 511);
        for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
            const uint rowBase = kCellsPerDomain + uint(northCell) * kDomainDimension;
            for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
                const SurfaceCellState cellState = surfaceStates[rowBase + uint(eastCell)];
                const float rawSurfaceOffsetMeters = computeLocalSurfaceColumnElevationMeters(
                    1u, cellState.substrateAndMaterial.x, cellState.depthMomentumTemperature.x,
                    domain1ReferenceDepth, cellState.precisionAndThermodynamics.w, planetReferenceDepth
                );
                const float rawSolidOffsetMeters = rawSurfaceOffsetMeters - computeProbeLiquidDepthMeters(cellState);
                maximumRawSurfaceOffsetMeters = max(maximumRawSurfaceOffsetMeters, rawSurfaceOffsetMeters);
                maximumRawSolidOffsetMeters = max(maximumRawSolidOffsetMeters, rawSolidOffsetMeters);

                const float mobileDepthMeters = rawSurfaceOffsetMeters - rawSolidOffsetMeters;
                const bool wetColumn = mobileDepthMeters > 0.05;
                containsWetColumn = containsWetColumn || wetColumn;
                containsDryColumn = containsDryColumn || !wetColumn;
                if (rawSurfaceOffsetMeters == maximumRawSurfaceOffsetMeters) {
                    depthAtMaximumSurfaceMeters = mobileDepthMeters;
                }
            }
        }
    }
    outMaximumSolidHeightMeters = maximumRawSolidOffsetMeters - coarseCellCurvatureDropMeters;
    outMaximumSurfaceHeightMeters = maximumRawSurfaceOffsetMeters - coarseCellCurvatureDropMeters;
    // Mixed cells cannot establish contact anywhere inside their pooled footprint.
    outLiquidDepthAtMaximumSurfaceMeters = containsWetColumn
        ? (containsDryColumn ? 0.0 : depthAtMaximumSurfaceMeters)
        : (containsDryColumn ? -1.0 : 0.0);
}

// All threads write distinct columns. The descriptor anchors both D0-aligned patches to the sampled corner.
