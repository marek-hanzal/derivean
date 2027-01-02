// Cohesive VolumeStack Pass 4b (Part 1, 616 lines): single-owner world-locked slender 5-6-sided prismatic cooling
// columns with bounded-displacement Jacobian-safe 3D cooling-fan warp, exact 1-Lipschitz flat perpendicular stepped
// hexagonal crowns, crisp 2-4 cm interlocking cooling joints with solid recessed joint floor (zero corner holes and
// zero smooth-min welding), irregular tilted V-notch transverse cross-fractures with subtle per-drum lateral steps,
// composable mechanical-weathering bevel, and per-column/per-drum mineral variation (Aydin & DeGraff 1988; Goehring &
// Morris 2008; Hetényi et al. 2012; Quilez 2013 Voronoi/sdHexPrism; docs/credits.md).
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

float hashPrismaticCellUnitFloat(int3 cellCoordinate, uint seedSalt) {
    uint hashState = hashSparseSdfInteger(uint(cellCoordinate.x) ^ seedSalt);
    hashState = hashSparseSdfInteger(hashState ^ uint(cellCoordinate.y) * 374761393u);
    hashState = hashSparseSdfInteger(hashState ^ uint(cellCoordinate.z) * 668265263u);
    return float(hashState & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

struct WorldLockedCoolingPlaneFrame {
    int2 anchorCellOrigin;
    float2 anchorFractionUnits;
    float2 inverseJacobianRowEast;
    float2 inverseJacobianRowSouth;
    float3 faceAxisU;
    float3 faceAxisV;
    float spacingMeters;
    float inverseSpacingMeters;
};

void reduceScalarAnchorToExactPeriodCell(int wholeMeters, float fractionMeters, float periodMeters, out int cellOut,
                                         out float unitFractionOut) {
    const float safePeriod = max(periodMeters, 1.0e-3);
    const float periodHigh = round(safePeriod * 64.0) * (1.0 / 64.0);
    const float periodLow = safePeriod - periodHigh;
    const int baseQuotient = int(floor(float(wholeMeters) / safePeriod));
    const int quotientHigh = (baseQuotient / 4096) * 4096;
    const int quotientLow = baseQuotient - quotientHigh;
    const float remainderMeters =
        ((float(wholeMeters) - float(quotientHigh) * periodHigh) - float(quotientLow) * periodHigh) -
        float(baseQuotient) * periodLow + fractionMeters;
    const float normalizedPosition = remainderMeters / safePeriod;
    const float cellAdjustment = floor(normalizedPosition);
    cellOut = baseQuotient + int(cellAdjustment);
    unitFractionOut = normalizedPosition - cellAdjustment;
}

// Dominant cubed-sphere face world-locked 2D cooling plane: exact integer anchor cell origin (always even row Y so
// staggered hex odd-row parity matches across re-anchors), sub-millimeter local units, and analytic 2x2 Jacobian.
WorldLockedCoolingPlaneFrame buildWorldLockedCoolingPlaneFrame(SparseSdfGridUniforms grid, float cellSpacingMeters) {
    WorldLockedCoolingPlaneFrame frame;
    frame.spacingMeters = max(cellSpacingMeters, 0.20);
    frame.inverseSpacingMeters = 1.0 / frame.spacingMeters;

    const float3 up = grid.chartUpWorldAndBandACutout.xyz;
    const int3 anchorWhole = grid.anchorWorldWholeMetersAndSeedLow.xyz;
    const float3 anchorFraction = grid.anchorWorldFractionAndSeedHigh.xyz;
    int anchorWholeU = anchorWhole.x;
    int anchorWholeV = anchorWhole.z;
    float anchorFractionU = anchorFraction.x;
    float anchorFractionV = anchorFraction.z;
    if (abs(up.y) >= abs(up.x) && abs(up.y) >= abs(up.z)) {
        const float signV = up.y >= 0.0 ? 1.0 : -1.0;
        frame.faceAxisU = float3(1.0, 0.0, 0.0);
        frame.faceAxisV = float3(0.0, 0.0, signV);
        anchorWholeU = anchorWhole.x;
        anchorWholeV = up.y >= 0.0 ? anchorWhole.z : -anchorWhole.z;
        anchorFractionU = anchorFraction.x;
        anchorFractionV = anchorFraction.z * signV;
    } else if (abs(up.x) >= abs(up.z)) {
        const float signU = up.x >= 0.0 ? -1.0 : 1.0;
        frame.faceAxisU = float3(0.0, 0.0, signU);
        frame.faceAxisV = float3(0.0, -1.0, 0.0);
        anchorWholeU = up.x >= 0.0 ? -anchorWhole.z : anchorWhole.z;
        anchorWholeV = -anchorWhole.y;
        anchorFractionU = anchorFraction.z * signU;
        anchorFractionV = -anchorFraction.y;
    } else {
        const float signU = up.z >= 0.0 ? 1.0 : -1.0;
        frame.faceAxisU = float3(signU, 0.0, 0.0);
        frame.faceAxisV = float3(0.0, -1.0, 0.0);
        anchorWholeU = up.z >= 0.0 ? anchorWhole.x : -anchorWhole.x;
        anchorWholeV = -anchorWhole.y;
        anchorFractionU = anchorFraction.x * signU;
        anchorFractionV = -anchorFraction.y;
    }

    int anchorColumnCell = 0;
    float anchorColumnFraction = 0.0;
    reduceScalarAnchorToExactPeriodCell(anchorWholeU, anchorFractionU, frame.spacingMeters, anchorColumnCell,
                                        anchorColumnFraction);
    static const float doubleHexagonalRowHeight = 1.73205080757;
    int anchorDoubleRowCell = 0;
    float anchorDoubleRowFraction = 0.0;
    reduceScalarAnchorToExactPeriodCell(anchorWholeV, anchorFractionV, frame.spacingMeters * doubleHexagonalRowHeight,
                                        anchorDoubleRowCell, anchorDoubleRowFraction);
    frame.anchorCellOrigin = int2(anchorColumnCell, anchorDoubleRowCell * 2);
    frame.anchorFractionUnits = float2(anchorColumnFraction, anchorDoubleRowFraction * doubleHexagonalRowHeight);

    const float3 east = grid.chartEastWorldAndRadius.xyz;
    const float3 south = grid.chartSouthWorldAndBandAOuter.xyz;
    const float jacobianUEast = dot(east, frame.faceAxisU);
    const float jacobianUSouth = dot(south, frame.faceAxisU);
    const float jacobianVEast = dot(east, frame.faceAxisV);
    const float jacobianVSouth = dot(south, frame.faceAxisV);
    const float determinant = jacobianUEast * jacobianVSouth - jacobianUSouth * jacobianVEast;
    const float inverseDeterminant = abs(determinant) > 0.15 ? (1.0 / determinant) : 1.0;
    frame.inverseJacobianRowEast = float2(jacobianVSouth, -jacobianUSouth) * inverseDeterminant;
    frame.inverseJacobianRowSouth = float2(-jacobianVEast, jacobianUEast) * inverseDeterminant;
    return frame;
}

float2 projectChartXZToCoolingPlaneUnits(WorldLockedCoolingPlaneFrame frame, SparseSdfGridUniforms grid,
                                         float2 shearedChartXZ) {
    const float planetRadiusMeters = grid.chartEastWorldAndRadius.w;
    const float sagittaMeters =
        planetRadiusMeters > 1000.0 ? (dot(shearedChartXZ, shearedChartXZ) / (2.0 * planetRadiusMeters)) : 0.0;
    const float3 worldDelta =
        shearedChartXZ.x * grid.chartEastWorldAndRadius.xyz +
        shearedChartXZ.y * grid.chartSouthWorldAndBandAOuter.xyz -
        sagittaMeters * grid.chartUpWorldAndBandACutout.xyz;
    const float2 projectedMeters = float2(dot(worldDelta, frame.faceAxisU), dot(worldDelta, frame.faceAxisV));
    return frame.anchorFractionUnits + projectedMeters * frame.inverseSpacingMeters;
}

float2 mapCoolingPlaneDeltaToChartXZ(WorldLockedCoolingPlaneFrame frame, float2 deltaCoolingUnits) {
    const float2 deltaMeters = deltaCoolingUnits * frame.spacingMeters;
    return float2(dot(frame.inverseJacobianRowEast, deltaMeters), dot(frame.inverseJacobianRowSouth, deltaMeters));
}

// Computes exact world-locked 2D local cooling-plane coordinates along the dominant planet-fixed cubed-sphere face.
float2 computeWorldLockedCoolingPlaneUnits(SparseSdfGridUniforms grid, float2 shearedChartXZ,
                                           float cellSpacingMeters) {
    const WorldLockedCoolingPlaneFrame frame = buildWorldLockedCoolingPlaneFrame(grid, cellSpacingMeters);
    return projectChartXZToCoolingPlaneUnits(frame, grid, shearedChartXZ);
}

struct ColumnarCoolingFanWarpCache {
    float2 centerDisplacementXZ;
    float3 displacementGradientEast;
    float3 displacementGradientSouth;
};

ColumnarCoolingFanWarpCache makeEmptyColumnarCoolingFanWarpCache() {
    ColumnarCoolingFanWarpCache warpCache;
    warpCache.centerDisplacementXZ = float2(0.0, 0.0);
    warpCache.displacementGradientEast = float3(0.0, 0.0, 0.0);
    warpCache.displacementGradientSouth = float3(0.0, 0.0, 0.0);
    return warpCache;
}

// Bounded-displacement 3D world-locked cooling-fan warp with analytical chart-space Jacobian (Hetényi et al. 2012).
// Keeps ||grad_xz(warp)|| << 1 at all planetary elevations with zero caustic folding and zero elevation-clamp kink.
ColumnarCoolingFanWarpCache evaluateColumnarCoolingFanWarpCache(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                GpuGeologicalStackRecipe recipe) {
    ColumnarCoolingFanWarpCache warpCache = makeEmptyColumnarCoolingFanWarpCache();
    const float fanTiltStrength = saturate(recipe.pass4ColumnarCooling.z);
    if (fanTiltStrength <= 1.0e-4) {
        return warpCache;
    }
    const float fanWavelengthMeters = 64.0;
    const float fanDisplacementAmplitudeMeters = fanTiltStrength * 11.5;
    float3 rawValues;
    float3 rawGradientEast;
    float3 unusedGradientY;
    float3 rawGradientSouth;
    evaluateWorldLockedNoiseTripleValueAndGradientChart(grid, chartPointMeters, fanWavelengthMeters, 0x50524931u, 0u,
                                                        0x50524932u, false, rawValues, rawGradientEast, unusedGradientY,
                                                        rawGradientSouth);
    warpCache.centerDisplacementXZ = float2(rawValues.x, rawValues.z) * fanDisplacementAmplitudeMeters;
    warpCache.displacementGradientEast = rawGradientEast * fanDisplacementAmplitudeMeters;
    warpCache.displacementGradientSouth = rawGradientSouth * fanDisplacementAmplitudeMeters;
    return warpCache;
}

float2 computeHexagonalSeedCenterUnitsWorld(int2 localCellCoordinate, int2 anchorCellOrigin, uint planetSeed) {
    const float hexagonalRowHeight = 0.8660254;
    const int2 worldCellCoordinate = localCellCoordinate + anchorCellOrigin;
    const float jitterEast = (hashPrismaticCellUnitFloat(int3(worldCellCoordinate.x, 11, worldCellCoordinate.y),
                                                         planetSeed ^ 0x48455831u) -
                              0.5) *
                             0.32;
    const float jitterSouth = (hashPrismaticCellUnitFloat(int3(worldCellCoordinate.x, 23, worldCellCoordinate.y),
                                                          planetSeed ^ 0x48455832u) -
                               0.5) *
                              0.32;
    const float oddRowShift = (localCellCoordinate.y & 1) != 0 ? 0.5 : 0.0;
    return float2(float(localCellCoordinate.x) + oddRowShift + 0.5 + jitterEast,
                  (float(localCellCoordinate.y) + 0.5) * hexagonalRowHeight + jitterSouth);
}

float2 computeHexagonalSeedCenterUnits(int2 cellCoordinate, uint planetSeed) {
    return computeHexagonalSeedCenterUnitsWorld(cellCoordinate, int2(0, 0), planetSeed);
}

// Exact 1-Lipschitz Euclidean chamfered prism corner (composable mechanical-weathering bevel, zero blobbiness).
float evaluateChamferedPrismIntersectionMeters(float wallMeters, float capMeters, float bevelMeters) {
    const float2 shifted = float2(wallMeters + bevelMeters, capMeters + bevelMeters);
    return length(max(shifted, float2(0.0, 0.0))) + min(max(shifted.x, shifted.y), 0.0) - bevelMeters;
}

// Analytically exact flat crown plane perpendicular to the tilted column axis (grad == columnAxisUnit, ||grad|| == 1).
float evaluateCachedPerpendicularCrownMeters(float tierOffsetMeters, float2 deltaShearedMeters, float3 chartPointMeters,
                                             float solidBedElevationMeters, float2 terrainGradientXZ,
                                             float2 columnAxisTiltXZ, float cosineTilt,
                                             out float axialDepthBelowCrownMetersOut) {
    const float tiltDotGradient = dot(columnAxisTiltXZ, terrainGradientXZ);
    const float safeDenominator = clamp(1.0 - tiltDotGradient, 0.45, 2.20);
    const float2 horizontalOffsetAtBedMeters =
        deltaShearedMeters - columnAxisTiltXZ * (chartPointMeters.y - solidBedElevationMeters);
    const float rawCrownGroundMeters =
        solidBedElevationMeters + dot(horizontalOffsetAtBedMeters, terrainGradientXZ) / safeDenominator;
    const float crownGroundMeters =
        clamp(rawCrownGroundMeters, solidBedElevationMeters - 3.6, solidBedElevationMeters + 3.6);
    const float crownElevationMeters = crownGroundMeters + tierOffsetMeters;
    const float tiltScaleSquared = 1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ);
    const float crownSignedDistanceMeters =
        ((chartPointMeters.y - crownElevationMeters) * tiltScaleSquared - dot(deltaShearedMeters, columnAxisTiltXZ)) *
        cosineTilt;
    axialDepthBelowCrownMetersOut = max(-crownSignedDistanceMeters, 0.0);
    return crownSignedDistanceMeters;
}

float evaluateExactPerpendicularCrownMeters(int2 cellCoordinate, float2 deltaShearedMeters, float3 chartPointMeters,
                                            float solidBedElevationMeters, float2 terrainGradientXZ,
                                            float stepSpacingMeters, float2 columnAxisTiltXZ, float cosineTilt,
                                            uint planetSeed, out float axialDepthBelowCrownMetersOut) {
    const float tierHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 37, cellCoordinate.y), planetSeed ^ 0x53544550u);
    const float tierOffsetMeters = (floor(tierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
    return evaluateCachedPerpendicularCrownMeters(
        tierOffsetMeters, deltaShearedMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ,
        columnAxisTiltXZ, cosineTilt, axialDepthBelowCrownMetersOut);
}

// Evaluates signed horizontal distance from a neighbor column's bisector against one of its flanking neighbors.
float evaluateColumnarBisectorScaleMeters(float2 edgeNormalUnit, float cellSpacingMeters,
                                          ColumnarCoolingFanWarpCache fanWarpCache) {
    const float3 bisectorGradientChart =
        float3(edgeNormalUnit.x, 0.0, edgeNormalUnit.y) +
        edgeNormalUnit.x * fanWarpCache.displacementGradientEast +
        edgeNormalUnit.y * fanWarpCache.displacementGradientSouth;
    return cellSpacingMeters * rsqrt(max(dot(bisectorGradientChart, bisectorGradientChart), 0.25));
}

int2 computeCounterClockwiseHexagonalNeighborOffset(int2 centerCell, uint neighborIndex) {
    const int diagonalColumnShift = (centerCell.y & 1) != 0 ? 0 : -1;
    const int2 hexagonalNeighborOffsets[6] = {
        int2(1, 0),
        int2(diagonalColumnShift + 1, 1),
        int2(diagonalColumnShift, 1),
        int2(-1, 0),
        int2(diagonalColumnShift, -1),
        int2(diagonalColumnShift + 1, -1),
    };
    return hexagonalNeighborOffsets[neighborIndex];
}

float evaluateColumnarNeighborFlankSignedDistanceMeters(float2 coolingCoordinate, float2 neighborCenterUnits,
                                                        float2 flankCenterUnits, float cellSpacingMeters,
                                                        ColumnarCoolingFanWarpCache fanWarpCache) {
    const float2 flankAxisUnits = flankCenterUnits - neighborCenterUnits;
    const float2 flankNormalUnit = flankAxisUnits / max(length(flankAxisUnits), 1.0e-5);
    const float flankWallScaleMeters =
        evaluateColumnarBisectorScaleMeters(flankNormalUnit, cellSpacingMeters, fanWarpCache);
    const float2 flankMidpointUnits = 0.5 * (neighborCenterUnits + flankCenterUnits);
    return dot(coolingCoordinate - flankMidpointUnits, flankNormalUnit) * flankWallScaleMeters;
}

float evaluateColumnarDrumRadialShiftMeters(int2 cellCoordinate, int drumSegmentIndex, float2 outwardHorizontalUnit,
                                            uint planetSeed) {
    const float shiftEast =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, drumSegmentIndex * 53 + 17, cellCoordinate.y),
                                    planetSeed ^ 0x44525531u) -
         0.5) *
        0.013;
    const float shiftSouth =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, drumSegmentIndex * 59 + 19, cellCoordinate.y),
                                    planetSeed ^ 0x44525532u) -
         0.5) *
        0.013;
    return dot(float2(shiftEast, shiftSouth), outwardHorizontalUnit);
}

// Irregular non-periodic tilted transverse cross-fractures per column: sharp V-notch cleavage crack + subtle per-drum
// lateral step bounded strictly inside the joint clearance (zero regular lathe-turned rings, C1-safe tip floor).
float evaluateColumnarTransverseFractureOffsetMeters(int2 cellCoordinate, float2 deltaShearedMeters,
                                                     float axialDepthBelowCrownMeters, float wallMeters,
                                                     float capMeters, float stepSpacingMeters, float slopeGradient,
                                                     uint planetSeed, out float transverseFractureMaskOut,
                                                     out int drumSegmentIndexOut) {
    transverseFractureMaskOut = 0.0;
    drumSegmentIndexOut = 0;
    if (axialDepthBelowCrownMeters <= 0.07 || slopeGradient <= 0.14) {
        return 0.0;
    }

    const float columnIntervalHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 47, cellCoordinate.y), planetSeed ^ 0x43524F51u);
    const float columnCrossIntervalMeters = clamp(stepSpacingMeters * lerp(0.56, 1.32, columnIntervalHash), 0.48, 2.05);
    const float columnCrossPhase =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 53, cellCoordinate.y), planetSeed ^ 0x43524F53u);
    const float continuousSegmentCoordinate = axialDepthBelowCrownMeters / columnCrossIntervalMeters + columnCrossPhase;
    const int baseSegmentIndex = int(floor(continuousSegmentCoordinate));

    float nearestAbsoluteDistanceMeters = 1.0e6;
    float nearestSignedDistanceMeters = 0.0;
    int nearestFractureIndex = baseSegmentIndex;
    [unroll]
    for (int bandOffset = -1; bandOffset <= 1; ++bandOffset) {
        const int candidateFractureIndex = baseSegmentIndex + bandOffset;
        const float positionHash = hashPrismaticCellUnitFloat(
            int3(cellCoordinate.x, candidateFractureIndex * 17 + 7, cellCoordinate.y), planetSeed ^ 0x46524143u);
        const float fracturePositionFraction = lerp(0.18, 0.82, positionHash);
        const float tiltHashEast = hashPrismaticCellUnitFloat(
            int3(cellCoordinate.x, candidateFractureIndex * 23 + 3, cellCoordinate.y), planetSeed ^ 0x54494C54u) - 0.5;
        const float tiltHashSouth = hashPrismaticCellUnitFloat(
            int3(cellCoordinate.x, candidateFractureIndex * 31 + 5, cellCoordinate.y), planetSeed ^ 0x54494C55u) - 0.5;
        const float2 cleavageTiltSlope = float2(tiltHashEast, tiltHashSouth) * 0.24;
        const float fracturePlaneAxialMeters =
            (float(candidateFractureIndex) + fracturePositionFraction - columnCrossPhase) * columnCrossIntervalMeters +
            dot(deltaShearedMeters, cleavageTiltSlope);
        const float signedPlaneDistanceMeters = axialDepthBelowCrownMeters - fracturePlaneAxialMeters;
        const float absolutePlaneDistanceMeters = abs(signedPlaneDistanceMeters);
        if (absolutePlaneDistanceMeters < nearestAbsoluteDistanceMeters) {
            nearestAbsoluteDistanceMeters = absolutePlaneDistanceMeters;
            nearestSignedDistanceMeters = signedPlaneDistanceMeters;
            nearestFractureIndex = candidateFractureIndex;
        }
    }

    drumSegmentIndexOut = nearestSignedDistanceMeters < 0.0 ? nearestFractureIndex : (nearestFractureIndex + 1);
    const float crownClearanceMask = smoothstep(0.08, 0.22, axialDepthBelowCrownMeters);
    const float sideWallMask = smoothstep(-0.18, -0.02, wallMeters - capMeters);
    const float slopeActivationMask = smoothstep(0.14, 0.42, slopeGradient);
    const float activeMask = crownClearanceMask * sideWallMask * slopeActivationMask;
    if (activeMask <= 1.0e-4) {
        return 0.0;
    }

    const float fractureSeverityHash = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, nearestFractureIndex * 41 + 11, cellCoordinate.y), planetSeed ^ 0x4352414Bu);
    const float fractureWidthHash = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, nearestFractureIndex * 43 + 13, cellCoordinate.y), planetSeed ^ 0x57494454u);
    const float fractureHalfWidthMeters = lerp(0.013, 0.021, fractureWidthHash);
    const float fractureDepthMeters =
        fractureSeverityHash < 0.18 ? 0.004 : lerp(0.014, 0.023, (fractureSeverityHash - 0.18) / 0.82);

    // Linear V-notch cleavage wedge with 1.5 mm C1 apex floor (zero sinusoidal ring profile, noise-free normals).
    const float regularizedPlaneDistanceMeters =
        sqrt(nearestAbsoluteDistanceMeters * nearestAbsoluteDistanceMeters + 2.25e-6);
    const float sharpVNotchFactor = saturate(1.0 - regularizedPlaneDistanceMeters / fractureHalfWidthMeters);

    const float radialLengthMeters = max(length(deltaShearedMeters), 0.05);
    const float2 outwardHorizontalUnit = -deltaShearedMeters / radialLengthMeters;
    const float upperDrumShiftMeters =
        evaluateColumnarDrumRadialShiftMeters(cellCoordinate, nearestFractureIndex, outwardHorizontalUnit, planetSeed);
    const float lowerDrumShiftMeters = evaluateColumnarDrumRadialShiftMeters(
        cellCoordinate, nearestFractureIndex + 1, outwardHorizontalUnit, planetSeed);
    const float drumStepBlend =
        smoothstep(-fractureHalfWidthMeters, fractureHalfWidthMeters, nearestSignedDistanceMeters);
    const float lateralStepMeters = lerp(upperDrumShiftMeters, lowerDrumShiftMeters, drumStepBlend);

    transverseFractureMaskOut = saturate(sharpVNotchFactor * activeMask);
    return (fractureDepthMeters * sharpVNotchFactor + lateralStepMeters) * activeMask;
}

float finalizeColumnarCoolingOpticsAndDistanceWithDetail(
    float colonnadeMeters, float currentSignedDistanceMeters, float activeWeight, float jointHalfWidthMeters,
    float closestEdgeDistanceMeters, int2 visualCell, int drumSegmentIndex, float capMinusWall,
    float transverseFractureMask, float jointFloorMask, uint planetSeed, out float jointCreviceProximityOut,
    out float exposedColumnMaskOut, out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
    const float watertightColonnadeMeters = min(colonnadeMeters, currentSignedDistanceMeters + 2.25);
    const float nearSurfaceFade = 1.0 - smoothstep(5.0, 10.0, abs(currentSignedDistanceMeters));
    const float effectiveWeight = activeWeight * nearSurfaceFade;
    const float verticalJointMask = 1.0 - smoothstep(0.0, jointHalfWidthMeters * 2.4, closestEdgeDistanceMeters);
    const float combinedCreviceMask = saturate(max(max(verticalJointMask, jointFloorMask), transverseFractureMask));
    jointCreviceProximityOut = combinedCreviceMask * effectiveWeight * 0.92;

    const float columnAlbedoHash =
        hashPrismaticCellUnitFloat(int3(visualCell.x, 67, visualCell.y), planetSeed ^ 0x414C4231u);
    const float columnTintHash =
        hashPrismaticCellUnitFloat(int3(visualCell.x, 71, visualCell.y), planetSeed ^ 0x54494E54u);
    const float columnFreshnessHash =
        hashPrismaticCellUnitFloat(int3(visualCell.x, 83, visualCell.y), planetSeed ^ 0x46525348u);
    const float drumToneHash = hashPrismaticCellUnitFloat(
        int3(visualCell.x, drumSegmentIndex * 37 + 29, visualCell.y), planetSeed ^ 0x4452544Eu);

    exposedColumnMaskOut = effectiveWeight * lerp(0.28, 1.0, columnFreshnessHash);

    const float crownTopMask = smoothstep(-0.025, 0.012, capMinusWall);
    const float perColumnTone = lerp(0.78, 1.32, columnAlbedoHash) * lerp(0.93, 1.07, drumToneHash);
    const float weatheredCrownBoost = lerp(1.0, lerp(1.03, 1.14, columnFreshnessHash), crownTopMask);
    const float creviceInteriorDarkening =
        lerp(1.0, 0.78, saturate(jointFloorMask * 0.85 + verticalJointMask * 0.42 + transverseFractureMask * 0.60));
    blockAlbedoModulationOut =
        lerp(1.0, perColumnTone * weatheredCrownBoost * creviceInteriorDarkening, effectiveWeight);
    blockMineralTintBiasOut =
        (lerp(-0.85, 0.75, columnTintHash) + 0.30 * crownTopMask * columnFreshnessHash - 0.25 * combinedCreviceMask) *
        effectiveWeight;
    return lerp(currentSignedDistanceMeters, watertightColonnadeMeters, effectiveWeight);
}

float finalizeColumnarCoolingOpticsAndDistance(float colonnadeMeters, float currentSignedDistanceMeters,
                                               float activeWeight, float jointHalfWidthMeters,
                                               float closestEdgeDistanceMeters, int2 visualCell, float capMinusWall,
                                               uint planetSeed, out float jointCreviceProximityOut,
                                               out float exposedColumnMaskOut, out float blockAlbedoModulationOut,
                                               out float blockMineralTintBiasOut) {
    return finalizeColumnarCoolingOpticsAndDistanceWithDetail(
        colonnadeMeters, currentSignedDistanceMeters, activeWeight, jointHalfWidthMeters, closestEdgeDistanceMeters,
        visualCell, 0, capMinusWall, 0.0, 0.0, planetSeed, jointCreviceProximityOut, exposedColumnMaskOut,
        blockAlbedoModulationOut, blockMineralTintBiasOut);
}

float evaluateColumnarCoolingJoints3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                      float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                      GpuGeologicalStackRecipe recipe, ColumnarCoolingFanWarpCache fanWarpCache,
                                      float3 offsetFromCenterMeters, float2 terrainGradientXZ, float activeWeight,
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
    const float2 fanDisplacementXZ =
        fanWarpCache.centerDisplacementXZ +
        float2(dot(fanWarpCache.displacementGradientEast, offsetFromCenterMeters),
               dot(fanWarpCache.displacementGradientSouth, offsetFromCenterMeters));
    const float2 columnAxisTiltXZ = clamp(
        -float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y),
        float2(-0.55, -0.55), float2(0.55, 0.55));
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ));
    const float2 shearedChartXZ = chartPointMeters.xz + fanDisplacementXZ;
    const WorldLockedCoolingPlaneFrame coolingFrame = buildWorldLockedCoolingPlaneFrame(grid, cellSpacingMeters);
    const int2 anchorCellOrigin = coolingFrame.anchorCellOrigin;
    const float2 coolingCoordinate = projectChartXZToCoolingPlaneUnits(coolingFrame, grid, shearedChartXZ);

    const float hexagonalRowHeight = 0.8660254;
    const int baseRow = int(floor(coolingCoordinate.y / hexagonalRowHeight));
    const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
    const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);

    int2 winningCell = int2(baseColumn, baseRow);
    float2 winningCenterUnits = float2(0.0, 0.0);
    float2 winningDeltaUnits = float2(0.0, 0.0);
    float winningDistanceSquared = 1.0e9;
    [unroll]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        const int candidateRow = baseRow + rowOffset;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidateCell = int2(baseColumn + columnOffset, candidateRow);
            const float2 centerUnits = computeHexagonalSeedCenterUnitsWorld(candidateCell, anchorCellOrigin, planetSeed);
            const float2 deltaUnits = centerUnits - coolingCoordinate;
            const float distanceSquared = dot(deltaUnits, deltaUnits);
            if (distanceSquared < winningDistanceSquared) {
                winningDistanceSquared = distanceSquared;
                winningCell = candidateCell;
                winningCenterUnits = centerUnits;
                winningDeltaUnits = deltaUnits;
            }
        }
    }

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    // Crisp interlocking cooling joints (1.1-1.8 cm half-width -> 2.2-3.6 cm full separation) + sharp rock chamfer.
    const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.028, 0.011, 0.018);
    const float columnEdgeBevelMeters = clamp(recipe.pass4And5Talus.y * 0.35, 0.006, 0.015);
    const float verticalEdgeBevelMeters = min(columnEdgeBevelMeters * 0.75, 0.010);

    // 6 counter-clockwise hexagonal neighbors around winningCell so (neighborIndex - 1) and (neighborIndex + 1)
    // directly supply each neighbor prism's flanking wall planes for exact corner clipping at 3-column junctions.
    int2 neighborCells[6];
    float2 neighborCentersUnits[6];
    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        neighborCells[neighborIndex] =
            winningCell + computeCounterClockwiseHexagonalNeighborOffset(winningCell, neighborIndex);
        neighborCentersUnits[neighborIndex] =
            computeHexagonalSeedCenterUnitsWorld(neighborCells[neighborIndex], anchorCellOrigin, planetSeed);
    }

    float winningAxialDepthMeters = 0.0;
    const float2 winningDeltaMeters = mapCoolingPlaneDeltaToChartXZ(coolingFrame, winningDeltaUnits);
    const float winningCapMeters = evaluateExactPerpendicularCrownMeters(
        winningCell + anchorCellOrigin, winningDeltaMeters, chartPointMeters, solidBedElevationMeters,
        terrainGradientXZ, stepSpacingMeters, columnAxisTiltXZ, cosineTilt, planetSeed, winningAxialDepthMeters);

    float closestEdgeMeters = 1.0e6;
    float secondClosestEdgeMeters = 1.0e6;
    float minimumNeighborPrismMeters = 1.0e6;
    float unshrunkenInsideMeters = -1.0e6;
    float minimumUnshrunkenNeighborMeters = 1.0e6;

    int2 closestNeighborCell = winningCell;
    float2 closestNeighborDeltaMeters = float2(0.0, 0.0);
    float closestNeighborWallMeters = 1.0e6;
    float closestNeighborCapMeters = 1.0e6;
    float closestNeighborAxialDepthMeters = 0.0;

    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        const float2 neighborCenterUnits = neighborCentersUnits[neighborIndex];
        const float2 neighborDeltaUnits = neighborCenterUnits - coolingCoordinate;
        const float2 edgeAxisUnits = neighborCenterUnits - winningCenterUnits;
        const float2 edgeNormalUnit = edgeAxisUnits / max(length(edgeAxisUnits), 1.0e-5);
        const float wallScaleMeters =
            evaluateColumnarBisectorScaleMeters(edgeNormalUnit, cellSpacingMeters, fanWarpCache);
        const float bisectorDistanceMeters =
            dot(0.5 * (winningDeltaUnits + neighborDeltaUnits), edgeNormalUnit) * wallScaleMeters;
        if (bisectorDistanceMeters < closestEdgeMeters) {
            secondClosestEdgeMeters = closestEdgeMeters;
            closestEdgeMeters = bisectorDistanceMeters;
        } else if (bisectorDistanceMeters < secondClosestEdgeMeters) {
            secondClosestEdgeMeters = bisectorDistanceMeters;
        }

        const uint previousIndex = (neighborIndex + 5u) % 6u;
        const uint nextIndex = (neighborIndex + 1u) % 6u;
        const float previousFlankDistanceMeters = evaluateColumnarNeighborFlankSignedDistanceMeters(
            coolingCoordinate, neighborCenterUnits, neighborCentersUnits[previousIndex], cellSpacingMeters,
            fanWarpCache);
        const float nextFlankDistanceMeters = evaluateColumnarNeighborFlankSignedDistanceMeters(
            coolingCoordinate, neighborCenterUnits, neighborCentersUnits[nextIndex], cellSpacingMeters, fanWarpCache);
        const float unshrunkenFlankWallMeters = max(previousFlankDistanceMeters, nextFlankDistanceMeters);

        float neighborAxialDepthMeters = 0.0;
        const float2 neighborDeltaMeters = mapCoolingPlaneDeltaToChartXZ(coolingFrame, neighborDeltaUnits);
        const float neighborCapMeters = evaluateExactPerpendicularCrownMeters(
            neighborCells[neighborIndex] + anchorCellOrigin, neighborDeltaMeters, chartPointMeters,
            solidBedElevationMeters, terrainGradientXZ, stepSpacingMeters, columnAxisTiltXZ, cosineTilt, planetSeed,
            neighborAxialDepthMeters);

        const float sharedWallMeters = bisectorDistanceMeters + jointHalfWidthMeters;
        const float neighborWallMeters = evaluateChamferedPrismIntersectionMeters(
            sharedWallMeters, unshrunkenFlankWallMeters + jointHalfWidthMeters, verticalEdgeBevelMeters);
        const float neighborPrismMeters =
            evaluateChamferedPrismIntersectionMeters(neighborWallMeters, neighborCapMeters, columnEdgeBevelMeters);
        if (neighborPrismMeters < minimumNeighborPrismMeters) {
            minimumNeighborPrismMeters = neighborPrismMeters;
            closestNeighborCell = neighborCells[neighborIndex];
            closestNeighborDeltaMeters = neighborDeltaMeters;
            closestNeighborWallMeters = neighborWallMeters;
            closestNeighborCapMeters = neighborCapMeters;
            closestNeighborAxialDepthMeters = neighborAxialDepthMeters;
        }

        if (winningCapMeters <= 0.0) {
            const float distanceToNeighborAirMeters =
                length(float2(max(bisectorDistanceMeters, 0.0), max(-neighborCapMeters, 0.0)));
            unshrunkenInsideMeters = max(unshrunkenInsideMeters, -distanceToNeighborAirMeters);
        } else {
            const float unshrunkenNeighborWallMeters = max(bisectorDistanceMeters, unshrunkenFlankWallMeters);
            minimumUnshrunkenNeighborMeters =
                min(minimumUnshrunkenNeighborMeters, max(unshrunkenNeighborWallMeters, neighborCapMeters));
        }
    }

    const float winningWallMeters = evaluateChamferedPrismIntersectionMeters(
        jointHalfWidthMeters - closestEdgeMeters, jointHalfWidthMeters - secondClosestEdgeMeters,
        verticalEdgeBevelMeters);
    float winningPrismMeters =
        evaluateChamferedPrismIntersectionMeters(winningWallMeters, winningCapMeters, columnEdgeBevelMeters);

    float winningCrossFractureMask = 0.0;
    int winningDrumSegmentIndex = 0;
    winningPrismMeters += evaluateColumnarTransverseFractureOffsetMeters(
        winningCell + anchorCellOrigin, winningDeltaMeters, winningAxialDepthMeters, winningWallMeters, winningCapMeters,
        stepSpacingMeters, slopeGradient, planetSeed, winningCrossFractureMask, winningDrumSegmentIndex);

    float neighborCrossFractureMask = 0.0;
    int neighborDrumSegmentIndex = 0;
    if (minimumNeighborPrismMeters < winningPrismMeters + 0.12) {
        minimumNeighborPrismMeters += evaluateColumnarTransverseFractureOffsetMeters(
            closestNeighborCell + anchorCellOrigin, closestNeighborDeltaMeters, closestNeighborAxialDepthMeters,
            closestNeighborWallMeters, closestNeighborCapMeters, stepSpacingMeters, slopeGradient, planetSeed,
            neighborCrossFractureMask, neighborDrumSegmentIndex);
    }

    float shrunkenColonnadeMeters = winningPrismMeters;
    int2 visualCell = winningCell + anchorCellOrigin;
    int visualDrumSegmentIndex = winningDrumSegmentIndex;
    float visualCapMinusWall = winningCapMeters - winningWallMeters;
    float visualCrossFractureMask = winningCrossFractureMask;
    if (minimumNeighborPrismMeters < winningPrismMeters) {
        shrunkenColonnadeMeters = minimumNeighborPrismMeters;
        visualCell = closestNeighborCell + anchorCellOrigin;
        visualDrumSegmentIndex = neighborDrumSegmentIndex;
        visualCapMinusWall = closestNeighborCapMeters - closestNeighborWallMeters;
        visualCrossFractureMask = neighborCrossFractureMask;
    }

    // Hard union with recessed unshrunken solid colonnade core caps inter-column crack depth cleanly (~5-7 cm) so
    // narrow 2-4 cm joints never open into dark triangular corner chimneys while vertical faces remain razor-sharp.
    const float unshrunkenColonnadeMeters = winningCapMeters <= 0.0
                                                ? max(winningCapMeters, unshrunkenInsideMeters)
                                                : min(winningCapMeters, minimumUnshrunkenNeighborMeters);
    const float jointRecessDepthMeters = clamp(jointHalfWidthMeters * 3.8, 0.048, 0.072);
    const float jointCoreMeters = unshrunkenColonnadeMeters + jointRecessDepthMeters;
    const float colonnadeMeters = min(shrunkenColonnadeMeters, jointCoreMeters);
    const float jointFloorMask = 1.0 - smoothstep(-0.004, 0.012, jointCoreMeters - shrunkenColonnadeMeters);

    return finalizeColumnarCoolingOpticsAndDistanceWithDetail(
        colonnadeMeters, currentSignedDistanceMeters, activeWeight, jointHalfWidthMeters, closestEdgeMeters, visualCell,
        visualDrumSegmentIndex, visualCapMinusWall, visualCrossFractureMask, jointFloorMask, planetSeed,
        jointCreviceProximityOut, exposedColumnMaskOut, blockAlbedoModulationOut, blockMineralTintBiasOut);
}
