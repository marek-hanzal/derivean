// VolumeStack Pass 4b (Part 1): World-locked slender 5-6-sided prismatic cooling columns with exact 1-Lipschitz flat
// perpendicular stepped hexagonal crowns, hairline cooling joints, staggered horizontal cross-fractures, composable
// mechanical-weathering bevel, and per-column mineral variation (Aydin & DeGraff 1988; Goehring & Morris 2008;
// Quilez 2013 Voronoi/sdHexPrism; docs/credits.md).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

float hashPrismaticCellUnitFloat(int3 cellCoordinate, uint seedSalt) {
    uint hashState = hashSparseSdfInteger(uint(cellCoordinate.x) ^ seedSalt);
    hashState = hashSparseSdfInteger(hashState ^ uint(cellCoordinate.y) * 374761393u);
    hashState = hashSparseSdfInteger(hashState ^ uint(cellCoordinate.z) * 668265263u);
    return float(hashState & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

// Computes exact split-precision 2D world-locked horizontal coordinates along the local chart tangent plane.
float2 computeWorldLockedCoolingPlaneUnits(SparseSdfGridUniforms grid, float2 shearedChartXZ,
                                           float cellSpacingMeters) {
    const float inverseSpacing = 1.0 / max(cellSpacingMeters, 0.20);
    const int3 anchorWhole = grid.anchorWorldWholeMetersAndSeedLow.xyz;
    const int3 anchorHigh = (anchorWhole >> 10) << 10;
    const int3 anchorLow = anchorWhole - anchorHigh;

    const float3 eastAxis = grid.chartEastWorldAndRadius.xyz;
    const float3 southAxis = grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 eastHigh = round(eastAxis * 1024.0) * (1.0 / 1024.0);
    const float3 eastLow = eastAxis - eastHigh;
    const float3 southHigh = round(southAxis * 1024.0) * (1.0 / 1024.0);
    const float3 southLow = southAxis - southHigh;

    const float anchorEastCycles =
        frac(dot(float3(anchorHigh), eastHigh) * inverseSpacing) +
        frac((dot(float3(anchorHigh), eastLow) + dot(float3(anchorLow), eastAxis)) * inverseSpacing);
    const float anchorSouthCycles =
        frac(dot(float3(anchorHigh), southHigh) * inverseSpacing) +
        frac((dot(float3(anchorHigh), southLow) + dot(float3(anchorLow), southAxis)) * inverseSpacing);

    const float localEastMeters = dot(grid.anchorWorldFractionAndSeedHigh.xyz, eastAxis) + shearedChartXZ.x;
    const float localSouthMeters = dot(grid.anchorWorldFractionAndSeedHigh.xyz, southAxis) + shearedChartXZ.y;
    return float2(anchorEastCycles + localEastMeters * inverseSpacing,
                  anchorSouthCycles + localSouthMeters * inverseSpacing);
}

// Smoothly fanning radial cooling-gradient tilt evaluated at macro elevation so columns remain straight prisms.
float2 evaluateColumnarCoolingFanTiltXZ(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                        GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe) {
    const float fanTiltStrength = saturate(recipe.pass4ColumnarCooling.z);
    if (fanTiltStrength <= 1.0e-4) {
        return float2(0.0, 0.0);
    }
    const float maximumTiltSlope = fanTiltStrength * 0.44;
    const float3 fanSamplePoint = float3(chartPointMeters.x, columnContext.elevationAndWater.y, chartPointMeters.z);
    const float tiltEast = evaluateWorldLockedNoiseSigned(grid, fanSamplePoint, 54.0, 0x50524931u) * maximumTiltSlope;
    const float tiltSouth = evaluateWorldLockedNoiseSigned(grid, fanSamplePoint, 54.0, 0x50524932u) * maximumTiltSlope;
    return float2(tiltEast, tiltSouth);
}

float2 computeHexagonalSeedCenterUnits(int2 cellCoordinate, uint planetSeed) {
    const float hexagonalRowHeight = 0.8660254;
    const float jitterEast = (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 11, cellCoordinate.y),
                                                         planetSeed ^ 0x48455831u) -
                              0.5) *
                             0.32;
    const float jitterSouth = (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 23, cellCoordinate.y),
                                                          planetSeed ^ 0x48455832u) -
                               0.5) *
                              0.32;
    const float oddRowShift = (cellCoordinate.y & 1) != 0 ? 0.5 : 0.0;
    return float2(float(cellCoordinate.x) + oddRowShift + 0.5 + jitterEast,
                  (float(cellCoordinate.y) + 0.5) * hexagonalRowHeight + jitterSouth);
}

// Exact 1-Lipschitz Euclidean chamfered prism corner (composable mechanical-weathering bevel, zero blobbiness).
float evaluateChamferedPrismIntersectionMeters(float wallMeters, float capMeters, float bevelMeters) {
    const float2 shifted = float2(wallMeters + bevelMeters, capMeters + bevelMeters);
    return length(max(shifted, float2(0.0, 0.0))) + min(max(shifted.x, shifted.y), 0.0) - bevelMeters;
}

// Analytically exact flat crown plane perpendicular to the tilted column axis (grad == columnAxisUnit, ||grad|| == 1).
float evaluateExactPerpendicularCrownMeters(int2 cellCoordinate, float2 deltaShearedMeters, float3 chartPointMeters,
                                            float solidBedElevationMeters, float macroElevationMeters,
                                            float2 terrainGradientXZ, float stepSpacingMeters, float2 columnAxisTiltXZ,
                                            float cosineTilt, uint planetSeed, out float axialDepthBelowCrownMetersOut) {
    const float tiltDotGradient = dot(columnAxisTiltXZ, terrainGradientXZ);
    const float safeDenominator = clamp(1.0 - tiltDotGradient, 0.45, 2.20);
    const float2 relativeHorizontalMeters =
        deltaShearedMeters - columnAxisTiltXZ * (chartPointMeters.y - macroElevationMeters);
    const float rawCrownGroundMeters =
        macroElevationMeters +
        ((solidBedElevationMeters - macroElevationMeters) + dot(relativeHorizontalMeters, terrainGradientXZ)) /
            safeDenominator;
    const float crownGroundMeters =
        clamp(rawCrownGroundMeters, solidBedElevationMeters - 3.6, solidBedElevationMeters + 3.6);

    const float tierHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 37, cellCoordinate.y), planetSeed ^ 0x53544550u);
    const float crownElevationMeters =
        crownGroundMeters + (floor(tierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
    const float tiltScaleSquared = 1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ);
    const float crownSignedDistanceMeters =
        ((chartPointMeters.y - crownElevationMeters) * tiltScaleSquared - dot(deltaShearedMeters, columnAxisTiltXZ)) *
        cosineTilt;
    axialDepthBelowCrownMetersOut = max(-crownSignedDistanceMeters, 0.0);
    return crownSignedDistanceMeters;
}

float evaluateColumnarCoolingJoints3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                      float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                      GpuGeologicalStackRecipe recipe, float2 columnAxisTiltXZ,
                                      float2 terrainGradientXZ, float activeWeight,
                                      out float jointCreviceProximityOut, out float exposedColumnMaskOut,
                                      out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
    jointCreviceProximityOut = 0.0;
    exposedColumnMaskOut = 0.0;
    blockAlbedoModulationOut = 1.0;
    blockMineralTintBiasOut = 0.0;
    if (activeWeight <= 1.0e-3 || abs(currentSignedDistanceMeters) > 10.5) {
        return currentSignedDistanceMeters;
    }

    const float cellRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cellSpacingMeters = cellRadiusMeters * 1.94;
    const float stepSpacingMeters = clamp(recipe.pass4ColumnarCooling.w, 0.65, 2.8);
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ));
    const float macroElevationMeters = columnContext.elevationAndWater.y;
    const float heightAboveMacroMeters = clamp(chartPointMeters.y - macroElevationMeters, -48.0, 48.0);
    const float2 shearedChartXZ = chartPointMeters.xz - columnAxisTiltXZ * heightAboveMacroMeters;
    const float2 coolingCoordinate = computeWorldLockedCoolingPlaneUnits(grid, shearedChartXZ, cellSpacingMeters);

    const float hexagonalRowHeight = 0.8660254;
    const int baseRow = int(floor(coolingCoordinate.y / hexagonalRowHeight));
    const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
    const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);

    int2 winningCell = int2(baseColumn, baseRow);
    float2 winningDeltaUnits = float2(0.0, 0.0);
    float winningDistanceSquared = 1.0e9;

    [unroll]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        const int candidateRow = baseRow + rowOffset;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidateCell = int2(baseColumn + columnOffset, candidateRow);
            const float2 centerUnits = computeHexagonalSeedCenterUnits(candidateCell, planetSeed);
            const float2 deltaUnits = centerUnits - coolingCoordinate;
            const float distanceSquared = dot(deltaUnits, deltaUnits);
            if (distanceSquared < winningDistanceSquared) {
                winningDistanceSquared = distanceSquared;
                winningCell = candidateCell;
                winningDeltaUnits = deltaUnits;
            }
        }
    }

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    // Razor-thin interlocking hairline joints (1.0-2.2 cm half-width) + composable mechanical-weathering bevel.
    const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.030, 0.010, 0.022);
    const float columnEdgeBevelMeters = clamp(recipe.pass4And5Talus.y * 0.20, 0.006, 0.035);

    float minimumEdgeDistanceMeters = 1.0e6;
    float minimumNeighborPrismMeters = 1.0e6;
    int2 closestVisualCell = winningCell;
    float closestVisualCapMinusWall = 0.0;

    // Loop strictly around winningCell so 100% of all 5-6 polygonal Voronoi bisectors are always captured.
    [unroll]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        const int neighborRow = winningCell.y + rowOffset;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 neighborCell = int2(winningCell.x + columnOffset, neighborRow);
            if (neighborCell.x == winningCell.x && neighborCell.y == winningCell.y) {
                continue;
            }
            const float2 neighborCenterUnits = computeHexagonalSeedCenterUnits(neighborCell, planetSeed);
            const float2 neighborDeltaUnits = neighborCenterUnits - coolingCoordinate;
            const float2 edgeAxisUnits = neighborDeltaUnits - winningDeltaUnits;
            const float edgeAxisLength = max(length(edgeAxisUnits), 1.0e-5);
            const float2 edgeNormalUnit = edgeAxisUnits / edgeAxisLength;
            const float edgeDotTilt = dot(edgeNormalUnit, columnAxisTiltXZ);
            const float wallCosineFactor = rsqrt(1.0 + edgeDotTilt * edgeDotTilt);
            const float bisectorDistanceMeters =
                dot(0.5 * (winningDeltaUnits + neighborDeltaUnits), edgeNormalUnit) * cellSpacingMeters *
                wallCosineFactor;
            minimumEdgeDistanceMeters = min(minimumEdgeDistanceMeters, bisectorDistanceMeters);

            float unusedNeighborAxialDepth = 0.0;
            const float neighborCapMeters = evaluateExactPerpendicularCrownMeters(
                neighborCell, neighborDeltaUnits * cellSpacingMeters, chartPointMeters, solidBedElevationMeters,
                macroElevationMeters, terrainGradientXZ, stepSpacingMeters, columnAxisTiltXZ, cosineTilt, planetSeed,
                unusedNeighborAxialDepth);
            const float neighborWallMeters = bisectorDistanceMeters + jointHalfWidthMeters;
            const float neighborPrismMeters =
                evaluateChamferedPrismIntersectionMeters(neighborWallMeters, neighborCapMeters, columnEdgeBevelMeters);
            if (neighborPrismMeters < minimumNeighborPrismMeters) {
                minimumNeighborPrismMeters = neighborPrismMeters;
                closestVisualCell = neighborCell;
                closestVisualCapMinusWall = neighborCapMeters - neighborWallMeters;
            }
        }
    }

    float winningAxialDepthMeters = 0.0;
    const float winningCapMeters = evaluateExactPerpendicularCrownMeters(
        winningCell, winningDeltaUnits * cellSpacingMeters, chartPointMeters, solidBedElevationMeters,
        macroElevationMeters, terrainGradientXZ, stepSpacingMeters, columnAxisTiltXZ, cosineTilt, planetSeed,
        winningAxialDepthMeters);
    const float winningWallMeters = jointHalfWidthMeters - minimumEdgeDistanceMeters;
    float winningPrismMeters =
        evaluateChamferedPrismIntersectionMeters(winningWallMeters, winningCapMeters, columnEdgeBevelMeters);

    // Subtle horizontal cross-fractures perpendicular to the column axis every 0.65-1.35 m (staggered per column).
    const float cellCrossPhase =
        hashPrismaticCellUnitFloat(int3(winningCell.x, 53, winningCell.y), planetSeed ^ 0x43524F53u);
    const float crossSpacingMeters = clamp(stepSpacingMeters * 0.82, 0.65, 1.35);
    const float crossCycle = frac(winningAxialDepthMeters / crossSpacingMeters + cellCrossPhase);
    const float distanceToCrossJointMeters = min(crossCycle, 1.0 - crossCycle) * crossSpacingMeters;
    const float crossJointSlotMeters =
        0.011 * (1.0 - smoothstep(0.0, 0.030, distanceToCrossJointMeters)) * smoothstep(0.18, 0.55, slopeGradient);
    winningPrismMeters += crossJointSlotMeters;

    float colonnadeMeters = winningPrismMeters;
    int2 visualCell = winningCell;
    float capMinusWall = winningCapMeters - winningWallMeters;
    if (minimumNeighborPrismMeters < winningPrismMeters) {
        colonnadeMeters = minimumNeighborPrismMeters;
        visualCell = closestVisualCell;
        capMinusWall = closestVisualCapMinusWall;
    }

    const float watertightColonnadeMeters = min(colonnadeMeters, currentSignedDistanceMeters + 2.25);
    const float nearSurfaceFade = 1.0 - smoothstep(5.0, 10.0, abs(currentSignedDistanceMeters));
    const float effectiveWeight = activeWeight * nearSurfaceFade;
    const float hairlineJointMask = 1.0 - smoothstep(0.0, jointHalfWidthMeters * 3.0, minimumEdgeDistanceMeters);
    jointCreviceProximityOut = hairlineJointMask * effectiveWeight * 0.68;
    exposedColumnMaskOut = effectiveWeight;

    const float columnAlbedoHash =
        hashPrismaticCellUnitFloat(int3(visualCell.x, 67, visualCell.y), planetSeed ^ 0x414C4231u);
    const float crownTopMask = smoothstep(-0.04, 0.015, capMinusWall);
    blockAlbedoModulationOut =
        lerp(1.0, lerp(0.92, 1.32, columnAlbedoHash) * lerp(1.0, 1.24, crownTopMask), effectiveWeight);
    blockMineralTintBiasOut =
        (lerp(-0.48, 0.28, columnAlbedoHash) + 0.52 * crownTopMask + 0.34 * hairlineJointMask) * effectiveWeight;
    return lerp(currentSignedDistanceMeters, watertightColonnadeMeters, effectiveWeight);
}
