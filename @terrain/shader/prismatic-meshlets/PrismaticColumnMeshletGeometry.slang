// Cohesive shared pure-geometry procedural 5-7-sided prismatic cooling column meshlet builder (551 lines):
// executes exact 2D counter-clockwise Sutherland-Hodgman Voronoi half-plane clipping on the staggered hexagonal
// cooling lattice with exact 2-4 cm cooling-joint inset, vertical corner bevels, beveled top rims, tilted polygonal
// cleavage caps, 3 irregular tilted V-notch transverse cross-fracture bands with subtle per-drum lateral offsets,
// deep rooted base skirts, and watertight per-corner recessed dark joint floors (zero voxel jaggies, zero black holes).
// References: Aydin & DeGraff (1988); Goehring & Morris (2008); Hetényi et al. (2012) (docs/credits.md).
#pragma once

#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"
#include "sparse-sdf/VolumeStackPrismaticColumns.slang"

struct PrismaticColumnClippedPolygon2D {
    uint vertexCount;
    float2 verticesUnits[10];
    int edgeNeighborIndices[10];
};

struct PrismaticColumnGeometryInputs {
    int2 cellCoordinate;
    uint planetSeed;
    float cellSpacingMeters;
    float jointHalfWidthMeters;
    float verticalEdgeBevelMeters;
    float topRimBevelMeters;
    float stepSpacingMeters;
    float jointRecessDepthMeters;
    float2 columnCenterCoolingUnits;
    float2 columnCrownChartXZ;
    float columnCrownElevationMeters;
    float solidBedElevationMeters;
    float2 columnAxisTiltXZ;
    float2 inverseFanJacobianRowEast;
    float2 inverseFanJacobianRowSouth;
    float2 neighborCenterCoolingUnits[12];
    float neighborCrownElevationsMeters[12];
    float minimumBaseElevationMeters;
    float activeWeight;
    uint matterClass;
    float3 baseLinearAlbedoRgb;
    float baseRoughness;
};

// Shared initializer computing the 2x2 inverse cooling-fan Jacobian, exact 3D total-derivative column axis tilt,
// and geometric chamfer/joint parameters identically across production Band A (@render) and @catalog builders.
PrismaticColumnGeometryInputs initializePrismaticColumnGeometryInputs(
    int2 cellCoordinate, uint planetSeed, float cellRadiusMeters, float stepSpacingMeters, float sharpEdgeBevelMeters,
    float2 centerCoolingUnits, float2 columnCrownChartXZ, float crownElevationMeters, float solidBedElevationMeters,
    ColumnarCoolingFanWarpCache fanWarpCache, float minimumBaseElevationMeters, float activeWeight, uint matterClass,
    float3 baseLinearAlbedoRgb, float baseRoughness,
    float2 coolingToChartRowEast = float2(1.0, 0.0), float2 coolingToChartRowSouth = float2(0.0, 1.0)) {
    const float jacobianEastEast = 1.0 + fanWarpCache.displacementGradientEast.x;
    const float jacobianEastSouth = fanWarpCache.displacementGradientEast.z;
    const float jacobianSouthEast = fanWarpCache.displacementGradientSouth.x;
    const float jacobianSouthSouth = 1.0 + fanWarpCache.displacementGradientSouth.z;
    const float determinant = jacobianEastEast * jacobianSouthSouth - jacobianEastSouth * jacobianSouthEast;
    const float safeInverseDeterminant = abs(determinant) > 0.15 ? (1.0 / determinant) : 1.0;

    const float2 fanInverseRowEast = float2(jacobianSouthSouth, -jacobianEastSouth) * safeInverseDeterminant;
    const float2 fanInverseRowSouth = float2(-jacobianSouthEast, jacobianEastEast) * safeInverseDeterminant;
    // Compose inverseFanJacobian * inverseCoolingPlaneJacobian so deltaCoolingUnits map directly to chartXZ meters.
    const float2 inverseJacobianRowEast = float2(
        fanInverseRowEast.x * coolingToChartRowEast.x + fanInverseRowEast.y * coolingToChartRowSouth.x,
        fanInverseRowEast.x * coolingToChartRowEast.y + fanInverseRowEast.y * coolingToChartRowSouth.y);
    const float2 inverseJacobianRowSouth = float2(
        fanInverseRowSouth.x * coolingToChartRowEast.x + fanInverseRowSouth.y * coolingToChartRowSouth.x,
        fanInverseRowSouth.x * coolingToChartRowEast.y + fanInverseRowSouth.y * coolingToChartRowSouth.y);
    const float2 verticalWarpGradient =
        float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y);
    const float2 exactColumnAxisTiltXZ = -float2(
        dot(fanInverseRowEast, verticalWarpGradient),
        dot(fanInverseRowSouth, verticalWarpGradient));

    PrismaticColumnGeometryInputs inputs;
    inputs.cellCoordinate = cellCoordinate;
    inputs.planetSeed = planetSeed;
    inputs.cellSpacingMeters = cellRadiusMeters * 1.94;
    inputs.jointHalfWidthMeters = clamp(cellRadiusMeters * 0.028, 0.011, 0.018);
    inputs.verticalEdgeBevelMeters = clamp(sharpEdgeBevelMeters * 0.43, 0.010, 0.017);
    inputs.topRimBevelMeters = clamp(sharpEdgeBevelMeters * 0.58, 0.014, 0.024);
    inputs.stepSpacingMeters = stepSpacingMeters;
    inputs.jointRecessDepthMeters = clamp(inputs.jointHalfWidthMeters * 4.2, 0.052, 0.080);
    inputs.columnCenterCoolingUnits = centerCoolingUnits;
    inputs.columnCrownChartXZ = columnCrownChartXZ;
    inputs.columnCrownElevationMeters = crownElevationMeters;
    inputs.solidBedElevationMeters = solidBedElevationMeters;
    inputs.columnAxisTiltXZ = clamp(exactColumnAxisTiltXZ, float2(-0.55, -0.55), float2(0.55, 0.55));
    inputs.inverseFanJacobianRowEast = inverseJacobianRowEast;
    inputs.inverseFanJacobianRowSouth = inverseJacobianRowSouth;
    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 12u; ++neighborIndex) {
        inputs.neighborCenterCoolingUnits[neighborIndex] = centerCoolingUnits;
        inputs.neighborCrownElevationsMeters[neighborIndex] = crownElevationMeters;
    }
    inputs.minimumBaseElevationMeters = minimumBaseElevationMeters;
    inputs.activeWeight = activeWeight;
    inputs.matterClass = matterClass;
    inputs.baseLinearAlbedoRgb = baseLinearAlbedoRgb;
    inputs.baseRoughness = baseRoughness;
    return inputs;
}

// Clips a 3D-CCW-from-above 2D convex polygon against half-plane dot(point, normalUnit) <= signedOffset.
void clipConvexPolygonHalfPlane2D(inout PrismaticColumnClippedPolygon2D polygonInOut, float2 normalUnit,
                                  float signedOffset, int neighborIdentifier) {
    if (polygonInOut.vertexCount < 3u) {
        polygonInOut.vertexCount = 0u;
        return;
    }
    float2 outputVertices[10];
    int outputNeighbors[10];
    [unroll]
    for (uint clearIndex = 0u; clearIndex < 10u; ++clearIndex) {
        outputVertices[clearIndex] = float2(0.0, 0.0);
        outputNeighbors[clearIndex] = -1;
    }
    uint outputCount = 0u;

    const uint inputCount = polygonInOut.vertexCount;
    [loop]
    for (uint edgeIndex = 0u; edgeIndex < inputCount; ++edgeIndex) {
        const uint nextIndex = (edgeIndex + 1u) < inputCount ? (edgeIndex + 1u) : 0u;
        const float2 startPoint = polygonInOut.verticesUnits[edgeIndex];
        const float2 endPoint = polygonInOut.verticesUnits[nextIndex];
        const int edgeNeighbor = polygonInOut.edgeNeighborIndices[edgeIndex];
        const float startSigned = dot(startPoint, normalUnit) - signedOffset;
        const float endSigned = dot(endPoint, normalUnit) - signedOffset;
        const bool startInside = startSigned <= 1.0e-5;
        const bool endInside = endSigned <= 1.0e-5;

        if (startInside && endInside) {
            if (outputCount < 10u) {
                outputVertices[outputCount] = endPoint;
                outputNeighbors[outputCount] = edgeNeighbor;
                ++outputCount;
            }
        } else if (startInside && !endInside) {
            const float denominator = startSigned - endSigned;
            const float parameter = abs(denominator) > 1.0e-6 ? saturate(startSigned / denominator) : 0.5;
            if (outputCount < 10u) {
                outputVertices[outputCount] = lerp(startPoint, endPoint, parameter);
                outputNeighbors[outputCount] = edgeNeighbor;
                ++outputCount;
            }
        } else if (!startInside && endInside) {
            const float denominator = startSigned - endSigned;
            const float parameter = abs(denominator) > 1.0e-6 ? saturate(startSigned / denominator) : 0.5;
            if (outputCount < 10u) {
                outputVertices[outputCount] = lerp(startPoint, endPoint, parameter);
                outputNeighbors[outputCount] = neighborIdentifier;
                ++outputCount;
            }
            if (outputCount < 10u) {
                outputVertices[outputCount] = endPoint;
                outputNeighbors[outputCount] = edgeNeighbor;
                ++outputCount;
            }
        }
    }

    // Shift edgeNeighbor tags so outputNeighbors[i] labels the edge from vertex[i] to vertex[(i + 1) % outputCount].
    polygonInOut.vertexCount = outputCount;
    [loop]
    for (uint vertexIndex = 0u; vertexIndex < outputCount; ++vertexIndex) {
        const uint nextVertexIndex = (vertexIndex + 1u) < outputCount ? (vertexIndex + 1u) : 0u;
        polygonInOut.verticesUnits[vertexIndex] = outputVertices[vertexIndex];
        polygonInOut.edgeNeighborIndices[vertexIndex] = outputNeighbors[nextVertexIndex];
    }
}

void compactPolygonToMaximumSides2D(inout PrismaticColumnClippedPolygon2D polygonInOut, uint maximumSides,
                                    float minimumEdgeLengthUnits) {
    if (polygonInOut.vertexCount < 3u) {
        polygonInOut.vertexCount = 0u;
        return;
    }
    float2 cleanedVertices[10];
    int cleanedNeighbors[10];
    [unroll]
    for (uint clearIndex = 0u; clearIndex < 10u; ++clearIndex) {
        cleanedVertices[clearIndex] = float2(0.0, 0.0);
        cleanedNeighbors[clearIndex] = -1;
    }
    uint cleanedCount = 0u;
    const uint originalCount = polygonInOut.vertexCount;
    [loop]
    for (uint vertexIndex = 0u; vertexIndex < originalCount; ++vertexIndex) {
        const float2 candidate = polygonInOut.verticesUnits[vertexIndex];
        if (cleanedCount > 0u &&
            length(candidate - cleanedVertices[cleanedCount - 1u]) < minimumEdgeLengthUnits) {
            continue;
        }
        cleanedVertices[cleanedCount] = candidate;
        cleanedNeighbors[cleanedCount] = polygonInOut.edgeNeighborIndices[vertexIndex];
        ++cleanedCount;
    }
    if (cleanedCount >= 3u && length(cleanedVertices[cleanedCount - 1u] - cleanedVertices[0u]) < minimumEdgeLengthUnits) {
        --cleanedCount;
    }
    if (cleanedCount > maximumSides) {
        cleanedCount = maximumSides;
    }
    polygonInOut.vertexCount = cleanedCount >= 3u ? cleanedCount : 0u;
    [loop]
    for (uint vertexIndex = 0u; vertexIndex < polygonInOut.vertexCount; ++vertexIndex) {
        polygonInOut.verticesUnits[vertexIndex] = cleanedVertices[vertexIndex];
        polygonInOut.edgeNeighborIndices[vertexIndex] = cleanedNeighbors[vertexIndex];
    }
}

// Builds exact 2D Voronoi polygon (either unshrunken with insetMeters == 0 or cooling-joint inset).
PrismaticColumnClippedPolygon2D buildVoronoiPolygon2D(PrismaticColumnGeometryInputs inputs, float insetMeters,
                                                      ColumnarCoolingFanWarpCache fanWarpCache) {
    PrismaticColumnClippedPolygon2D polygon;
    polygon.vertexCount = 4u;
    // Initial bounding square ordered strictly 3D-CCW-from-above (+X east, +Z south -> SE, NE, NW, SW).
    polygon.verticesUnits[0] = float2(1.25, 1.25);
    polygon.verticesUnits[1] = float2(1.25, -1.25);
    polygon.verticesUnits[2] = float2(-1.25, -1.25);
    polygon.verticesUnits[3] = float2(-1.25, 1.25);
    [unroll]
    for (uint initIndex = 0u; initIndex < 10u; ++initIndex) {
        polygon.edgeNeighborIndices[initIndex] = -1;
    }

    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 12u; ++neighborIndex) {
        const float2 deltaUnits = inputs.neighborCenterCoolingUnits[neighborIndex] - inputs.columnCenterCoolingUnits;
        const float distanceUnits = length(deltaUnits);
        if (distanceUnits <= 1.0e-4) {
            continue;
        }
        const float2 normalUnit = deltaUnits / distanceUnits;
        const float wallScaleMeters =
            evaluateColumnarBisectorScaleMeters(normalUnit, inputs.cellSpacingMeters, fanWarpCache);
        const float insetUnits = insetMeters / max(wallScaleMeters, 0.10);
        const float signedOffset = 0.5 * distanceUnits - insetUnits;
        clipConvexPolygonHalfPlane2D(polygon, normalUnit, signedOffset, int(neighborIndex));
        if (polygon.vertexCount < 3u) {
            break;
        }
    }
    compactPolygonToMaximumSides2D(polygon, prismaticColumnMaximumPolygonSides, insetMeters > 0.0 ? 0.018 : 0.008);
    return polygon;
}

float2 mapLocalCoolingUnitsToChartOffsetMeters(PrismaticColumnGeometryInputs inputs, float2 localCoolingUnits) {
    const float2 shearedMeters = localCoolingUnits * inputs.cellSpacingMeters;
    return float2(dot(inputs.inverseFanJacobianRowEast, shearedMeters),
                  dot(inputs.inverseFanJacobianRowSouth, shearedMeters));
}

float3 evaluatePrismaticColumnPointChartMeters(PrismaticColumnGeometryInputs inputs, float2 localChartOffsetXZ,
                                               float axialDepthBelowCrownMeters, float2 topCleavageTiltSlope,
                                               float capDishOffsetMeters) {
    const float tiltScaleSquared = 1.0 + dot(inputs.columnAxisTiltXZ, inputs.columnAxisTiltXZ);
    const float perpendicularCrownElevationMeters =
        inputs.columnCrownElevationMeters -
        dot(localChartOffsetXZ, inputs.columnAxisTiltXZ) / tiltScaleSquared +
        dot(localChartOffsetXZ, topCleavageTiltSlope) + capDishOffsetMeters;
    const float vertexElevationMeters = perpendicularCrownElevationMeters - axialDepthBelowCrownMeters;
    const float verticalDeltaFromCrownMeters = vertexElevationMeters - inputs.columnCrownElevationMeters;
    return float3(
        inputs.columnCrownChartXZ.x + localChartOffsetXZ.x + inputs.columnAxisTiltXZ.x * verticalDeltaFromCrownMeters,
        vertexElevationMeters,
        inputs.columnCrownChartXZ.y + localChartOffsetXZ.y + inputs.columnAxisTiltXZ.y * verticalDeltaFromCrownMeters);
}

// Emits all 209 vertices of one watertight, chamfered 5-7-sided cooling column into the destination vertex buffer
// and populates its 64-byte PrismaticColumnInstanceRecord. Returns true if the polygon is valid and active.
bool emitPrismaticColumnMeshlet(PrismaticColumnGeometryInputs inputs, ColumnarCoolingFanWarpCache fanWarpCache,
                                uint vertexBaseOffset, RWStructuredBuffer<PrismaticColumnMeshletVertex> vertexBuffer,
                                out PrismaticColumnInstanceRecord instanceRecordOut) {
    instanceRecordOut = (PrismaticColumnInstanceRecord)0;
    const PrismaticColumnClippedPolygon2D unshrunkenPolygon = buildVoronoiPolygon2D(inputs, 0.0, fanWarpCache);
    const PrismaticColumnClippedPolygon2D shrunkenPolygon =
        buildVoronoiPolygon2D(inputs, inputs.jointHalfWidthMeters, fanWarpCache);

    if (shrunkenPolygon.vertexCount < 3u || unshrunkenPolygon.vertexCount < 3u) {
        const float3 collapsePoint =
            float3(inputs.columnCrownChartXZ.x, inputs.columnCrownElevationMeters, inputs.columnCrownChartXZ.y);
        [loop]
        for (uint vertexIndex = 0u; vertexIndex < prismaticColumnTotalVertexCount; ++vertexIndex) {
            vertexBuffer[vertexBaseOffset + vertexIndex].chartPositionAndCreviceMask = float4(collapsePoint, 0.0);
        }
        return false;
    }

    // Build 2*N chamfered perimeter vertices around the shrunken polygon (1.2-1.8 cm vertical corner bevel strips).
    const uint sideCount = shrunkenPolygon.vertexCount;
    const float verticalBevelUnits = inputs.verticalEdgeBevelMeters / max(inputs.cellSpacingMeters, 0.20);
    float2 perimeterLocalOffsetsMeters[prismaticColumnPerimeterVertexCount];
    float2 perimeterOutwardUnits[prismaticColumnPerimeterVertexCount];
    [unroll]
    for (uint clearIndex = 0u; clearIndex < prismaticColumnPerimeterVertexCount; ++clearIndex) {
        perimeterLocalOffsetsMeters[clearIndex] = float2(0.0, 0.0);
        perimeterOutwardUnits[clearIndex] = float2(1.0, 0.0);
    }
    float maximumHorizontalRadiusMeters = 0.25;
    float2 shrunkenCentroidMeters = float2(0.0, 0.0);
    [loop]
    for (uint sideIndex = 0u; sideIndex < sideCount; ++sideIndex) {
        const float2 cornerMeters =
            mapLocalCoolingUnitsToChartOffsetMeters(inputs, shrunkenPolygon.verticesUnits[sideIndex]);
        shrunkenCentroidMeters += cornerMeters;
        maximumHorizontalRadiusMeters = max(maximumHorizontalRadiusMeters, length(cornerMeters));
    }
    shrunkenCentroidMeters *= (1.0 / float(sideCount));

    [loop]
    for (uint cornerIndex = 0u; cornerIndex < sideCount; ++cornerIndex) {
        const uint previousIndex = (cornerIndex + sideCount - 1u) % sideCount;
        const uint nextIndex = (cornerIndex + 1u) % sideCount;
        const float2 cornerUnits = shrunkenPolygon.verticesUnits[cornerIndex];
        const float2 previousEdgeUnits = cornerUnits - shrunkenPolygon.verticesUnits[previousIndex];
        const float2 nextEdgeUnits = shrunkenPolygon.verticesUnits[nextIndex] - cornerUnits;
        const float previousLength = max(length(previousEdgeUnits), 1.0e-5);
        const float nextLength = max(length(nextEdgeUnits), 1.0e-5);
        const float bevelBack = min(verticalBevelUnits, previousLength * 0.26);
        const float bevelForward = min(verticalBevelUnits, nextLength * 0.26);
        const float2 chamferStartUnits = cornerUnits - (previousEdgeUnits / previousLength) * bevelBack;
        const float2 chamferEndUnits = cornerUnits + (nextEdgeUnits / nextLength) * bevelForward;
        const float2 startMeters = mapLocalCoolingUnitsToChartOffsetMeters(inputs, chamferStartUnits);
        const float2 endMeters = mapLocalCoolingUnitsToChartOffsetMeters(inputs, chamferEndUnits);
        perimeterLocalOffsetsMeters[cornerIndex * 2u] = startMeters;
        perimeterLocalOffsetsMeters[cornerIndex * 2u + 1u] = endMeters;
        const float2 startRadial = startMeters - shrunkenCentroidMeters;
        const float2 endRadial = endMeters - shrunkenCentroidMeters;
        perimeterOutwardUnits[cornerIndex * 2u] = startRadial / max(length(startRadial), 1.0e-4);
        perimeterOutwardUnits[cornerIndex * 2u + 1u] = endRadial / max(length(endRadial), 1.0e-4);
    }
    const uint activePerimeterCount = sideCount * 2u;
    const float2 fallbackPerimeterOffset = perimeterLocalOffsetsMeters[0];
    const float2 fallbackOutwardUnit = perimeterOutwardUnits[0];
    [loop]
    for (uint padIndex = activePerimeterCount; padIndex < prismaticColumnPerimeterVertexCount; ++padIndex) {
        perimeterLocalOffsetsMeters[padIndex] = fallbackPerimeterOffset;
        perimeterOutwardUnits[padIndex] = fallbackOutwardUnit;
    }

    // Natural per-column polygonal cleavage cap tilt & subtle cup-and-ball fracture dish (zero flat-cylinder look).
    const float topTiltEast = (hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 101, inputs.cellCoordinate.y),
                                                          inputs.planetSeed ^ 0x544F5031u) - 0.5) * 0.16;
    const float topTiltSouth = (hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 107, inputs.cellCoordinate.y),
                                                           inputs.planetSeed ^ 0x544F5032u) - 0.5) * 0.16;
    const float2 topCleavageTiltSlope = float2(topTiltEast, topTiltSouth);
    const float capDishMeters = (hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 113, inputs.cellCoordinate.y),
                                                            inputs.planetSeed ^ 0x44495348u) - 0.5) * 0.018;

    // Determine exposed flank depth from the lowest adjacent neighbor crown & base substrate elevation.
    float lowestNeighborCrownElevation = inputs.columnCrownElevationMeters;
    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        lowestNeighborCrownElevation = min(lowestNeighborCrownElevation, inputs.neighborCrownElevationsMeters[neighborIndex]);
    }
    const float rootedBaseElevationMeters =
        min(inputs.minimumBaseElevationMeters, lowestNeighborCrownElevation - 2.25);
    const float totalColumnDepthMeters =
        clamp(inputs.columnCrownElevationMeters - rootedBaseElevationMeters, 0.85, 22.0);
    const float exposedWallHeightMeters =
        clamp(inputs.columnCrownElevationMeters - lowestNeighborCrownElevation + 0.45, 0.55, totalColumnDepthMeters - 0.12);

    // Deterministic irregular transverse cross-fracture bands (matching VolumeStackPrismaticColumns.slang spacing).
    const float spacingVariance = hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 47, inputs.cellCoordinate.y),
                                                             inputs.planetSeed ^ 0x43524F51u);
    const float crossIntervalMeters = clamp(inputs.stepSpacingMeters * lerp(0.56, 1.32, spacingVariance), 0.55, 1.95);
    const float crossPhase = hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 53, inputs.cellCoordinate.y),
                                                        inputs.planetSeed ^ 0x43524F53u);

    float bandDepthMeters[prismaticColumnCrossFractureBandCount];
    float bandHalfWidthMeters[prismaticColumnCrossFractureBandCount];
    float bandNotchDepthMeters[prismaticColumnCrossFractureBandCount];
    float2 bandCleavageTilt[prismaticColumnCrossFractureBandCount];
    float2 drumShiftsMeters[prismaticColumnCrossFractureBandCount + 1u];
    [unroll]
    for (uint clearBandIndex = 0u; clearBandIndex < prismaticColumnCrossFractureBandCount; ++clearBandIndex) {
        bandDepthMeters[clearBandIndex] = 0.0;
        bandHalfWidthMeters[clearBandIndex] = 0.002;
        bandNotchDepthMeters[clearBandIndex] = 0.0;
        bandCleavageTilt[clearBandIndex] = float2(0.0, 0.0);
    }

    [unroll]
    for (uint drumIndex = 0u; drumIndex <= prismaticColumnCrossFractureBandCount; ++drumIndex) {
        const float shiftEast =
            (hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, int(drumIndex) * 53 + 17, inputs.cellCoordinate.y),
                                        inputs.planetSeed ^ 0x44525531u) - 0.5) * 0.014;
        const float shiftSouth =
            (hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, int(drumIndex) * 59 + 19, inputs.cellCoordinate.y),
                                        inputs.planetSeed ^ 0x44525532u) - 0.5) * 0.014;
        drumShiftsMeters[drumIndex] = float2(shiftEast, shiftSouth);
    }

    float runningCursorDepthMeters = max(inputs.topRimBevelMeters + 0.24, crossPhase * crossIntervalMeters * 0.72 + 0.22);
    [unroll]
    for (uint bandIndex = 0u; bandIndex < prismaticColumnCrossFractureBandCount; ++bandIndex) {
        const float jitter = hashPrismaticCellUnitFloat(
            int3(inputs.cellCoordinate.x, int(bandIndex) * 17 + 7, inputs.cellCoordinate.y),
            inputs.planetSeed ^ 0x46524143u);
        const float tiltEast = hashPrismaticCellUnitFloat(
            int3(inputs.cellCoordinate.x, int(bandIndex) * 23 + 3, inputs.cellCoordinate.y),
            inputs.planetSeed ^ 0x54494C54u) - 0.5;
        const float tiltSouth = hashPrismaticCellUnitFloat(
            int3(inputs.cellCoordinate.x, int(bandIndex) * 31 + 5, inputs.cellCoordinate.y),
            inputs.planetSeed ^ 0x54494C55u) - 0.5;
        const float severity = hashPrismaticCellUnitFloat(
            int3(inputs.cellCoordinate.x, int(bandIndex) * 41 + 11, inputs.cellCoordinate.y),
            inputs.planetSeed ^ 0x4352414Bu);
        const float widthSample = hashPrismaticCellUnitFloat(
            int3(inputs.cellCoordinate.x, int(bandIndex) * 43 + 13, inputs.cellCoordinate.y),
            inputs.planetSeed ^ 0x57494454u);

        const float candidateDepth = runningCursorDepthMeters + lerp(0.55, 1.15, jitter) * crossIntervalMeters * (bandIndex == 0u ? 0.35 : 1.0);
        const bool bandVisible = candidateDepth < (exposedWallHeightMeters + 0.35) && candidateDepth < (totalColumnDepthMeters - 0.14);
        bandDepthMeters[bandIndex] = bandVisible ? candidateDepth : (totalColumnDepthMeters - 0.04);
        bandHalfWidthMeters[bandIndex] = bandVisible ? lerp(0.020, 0.032, widthSample) : 0.002;
        bandNotchDepthMeters[bandIndex] = bandVisible ? lerp(0.018, 0.028, severity) : 0.0;
        bandCleavageTilt[bandIndex] = bandVisible ? (float2(tiltEast, tiltSouth) * 0.22) : float2(0.0, 0.0);
        runningCursorDepthMeters = candidateDepth;
    }

    // Vertex 0: Top cap center.
    const float3 topCapCenterMeters = evaluatePrismaticColumnPointChartMeters(
        inputs, shrunkenCentroidMeters, 0.0, topCleavageTiltSlope, capDishMeters);
    vertexBuffer[vertexBaseOffset].chartPositionAndCreviceMask = float4(topCapCenterMeters, 0.0);

    // Emit Rings 0..11 (16 perimeter vertices each).
    const float safeTopBevelMeters = min(inputs.topRimBevelMeters, maximumHorizontalRadiusMeters * 0.16);
    [loop]
    for (uint perimeterIndex = 0u; perimeterIndex < prismaticColumnPerimeterVertexCount; ++perimeterIndex) {
        const float2 baseOffsetXZ = perimeterLocalOffsetsMeters[perimeterIndex];
        const float2 outwardUnit = perimeterOutwardUnits[perimeterIndex];
        const float2 topInnerOffsetXZ = baseOffsetXZ - outwardUnit * safeTopBevelMeters;
        const float2 baseOuterDrum0XZ = baseOffsetXZ + drumShiftsMeters[0];

        // Ring 0: Top cap inner rim (flat polygonal crown edge).
        const float3 ring0Point = evaluatePrismaticColumnPointChartMeters(
            inputs, topInnerOffsetXZ, 0.0, topCleavageTiltSlope, 0.0);
        vertexBuffer[vertexBaseOffset + 1u + 0u * prismaticColumnPerimeterVertexCount + perimeterIndex]
            .chartPositionAndCreviceMask = float4(ring0Point, 0.04);

        // Ring 1: Top rim outer bevel edge (crisp 45-degree stone chamfer rim).
        const float3 ring1Point = evaluatePrismaticColumnPointChartMeters(
            inputs, baseOuterDrum0XZ, safeTopBevelMeters, topCleavageTiltSlope, 0.0);
        vertexBuffer[vertexBaseOffset + 1u + 1u * prismaticColumnPerimeterVertexCount + perimeterIndex]
            .chartPositionAndCreviceMask = float4(ring1Point, 0.08);

        // Rings 2..10: Three irregular tilted V-notch transverse cross-fracture bands.
        float previousRingDepthMeters = safeTopBevelMeters + 0.01;
        [unroll]
        for (uint bandIndex = 0u; bandIndex < prismaticColumnCrossFractureBandCount; ++bandIndex) {
            const float cleavageSlopeOffset = dot(baseOffsetXZ, bandCleavageTilt[bandIndex]);
            const float halfWidth = bandHalfWidthMeters[bandIndex];
            const float notchDepth = bandNotchDepthMeters[bandIndex];
            const float bandCenterDepth = clamp(
                bandDepthMeters[bandIndex] + cleavageSlopeOffset,
                previousRingDepthMeters + halfWidth + 0.01,
                totalColumnDepthMeters - 0.03);
            const float upperLipDepth = max(previousRingDepthMeters, bandCenterDepth - halfWidth);
            const float lowerLipDepth = min(totalColumnDepthMeters - 0.01, bandCenterDepth + halfWidth);
            const float2 upperDrumOffset = baseOffsetXZ + drumShiftsMeters[bandIndex];
            const float2 lowerDrumOffset = baseOffsetXZ + drumShiftsMeters[bandIndex + 1u];
            const float2 notchApexOffset = 0.5 * (upperDrumOffset + lowerDrumOffset) - outwardUnit * notchDepth;
            const float notchCreviceValue = notchDepth > 0.002 ? 0.96 : 0.0;

            const uint bandBaseRing = 2u + bandIndex * 3u;
            vertexBuffer[vertexBaseOffset + 1u + (bandBaseRing + 0u) * prismaticColumnPerimeterVertexCount + perimeterIndex]
                .chartPositionAndCreviceMask = float4(
                    evaluatePrismaticColumnPointChartMeters(inputs, upperDrumOffset, upperLipDepth, topCleavageTiltSlope, 0.0),
                    0.06);
            vertexBuffer[vertexBaseOffset + 1u + (bandBaseRing + 1u) * prismaticColumnPerimeterVertexCount + perimeterIndex]
                .chartPositionAndCreviceMask = float4(
                    evaluatePrismaticColumnPointChartMeters(inputs, notchApexOffset, bandCenterDepth, topCleavageTiltSlope, 0.0),
                    notchCreviceValue);
            vertexBuffer[vertexBaseOffset + 1u + (bandBaseRing + 2u) * prismaticColumnPerimeterVertexCount + perimeterIndex]
                .chartPositionAndCreviceMask = float4(
                    evaluatePrismaticColumnPointChartMeters(inputs, lowerDrumOffset, lowerLipDepth, topCleavageTiltSlope, 0.0),
                    0.10);
            previousRingDepthMeters = lowerLipDepth + 0.005;
        }

        // Ring 11: Deep rooted base skirt anchored into underlying bedrock substrate.
        const float2 finalDrumOffset = baseOffsetXZ + drumShiftsMeters[prismaticColumnCrossFractureBandCount];
        const float3 baseSkirtPoint = evaluatePrismaticColumnPointChartMeters(
            inputs, finalDrumOffset, totalColumnDepthMeters, topCleavageTiltSlope, 0.0);
        vertexBuffer[vertexBaseOffset + 1u + 11u * prismaticColumnPerimeterVertexCount + perimeterIndex]
            .chartPositionAndCreviceMask = float4(baseSkirtPoint, 0.25);
    }

    // Watertight per-corner recessed dark joint floor (seals every 2-4 cm crack and 3-column triple junction with
    // zero sky gaps while staying strictly below min(crownSelf, neighborPrev, neighborNext) - jointRecessDepth).
    const uint unshrunkenCount = unshrunkenPolygon.vertexCount;
    float3 fallbackInnerFloor = topCapCenterMeters;
    float3 fallbackOuterFloor = topCapCenterMeters;
    [loop]
    for (uint cornerIndex = 0u; cornerIndex < prismaticColumnMaximumPolygonSides; ++cornerIndex) {
        if (cornerIndex < unshrunkenCount) {
            const uint previousEdge = (cornerIndex + unshrunkenCount - 1u) % unshrunkenCount;
            const int neighborA = unshrunkenPolygon.edgeNeighborIndices[previousEdge];
            const int neighborB = unshrunkenPolygon.edgeNeighborIndices[cornerIndex];
            float minimumCornerCrown = inputs.columnCrownElevationMeters;
            if (neighborA >= 0 && neighborA < 12) {
                minimumCornerCrown = min(minimumCornerCrown, inputs.neighborCrownElevationsMeters[neighborA]);
            }
            if (neighborB >= 0 && neighborB < 12) {
                minimumCornerCrown = min(minimumCornerCrown, inputs.neighborCrownElevationsMeters[neighborB]);
            }
            const float2 outerOffsetXZ =
                mapLocalCoolingUnitsToChartOffsetMeters(inputs, unshrunkenPolygon.verticesUnits[cornerIndex]);
            const float2 innerOffsetXZ = lerp(shrunkenCentroidMeters, outerOffsetXZ, 0.72);
            const float floorDepthBelowCrown = clamp(
                (inputs.columnCrownElevationMeters - minimumCornerCrown) + inputs.jointRecessDepthMeters,
                safeTopBevelMeters + 0.045,
                totalColumnDepthMeters - 0.02);
            const float3 innerFloorPoint = evaluatePrismaticColumnPointChartMeters(
                inputs, innerOffsetXZ, floorDepthBelowCrown, float2(0.0, 0.0), 0.0);
            const float3 outerFloorPoint = evaluatePrismaticColumnPointChartMeters(
                inputs, outerOffsetXZ, floorDepthBelowCrown, float2(0.0, 0.0), 0.0);
            if (cornerIndex == 0u) {
                fallbackInnerFloor = innerFloorPoint;
                fallbackOuterFloor = outerFloorPoint;
            }
            vertexBuffer[vertexBaseOffset + prismaticColumnJointFloorInnerVertexOffset + cornerIndex]
                .chartPositionAndCreviceMask = float4(innerFloorPoint, 1.0);
            vertexBuffer[vertexBaseOffset + prismaticColumnJointFloorOuterVertexOffset + cornerIndex]
                .chartPositionAndCreviceMask = float4(outerFloorPoint, 1.0);
        } else {
            vertexBuffer[vertexBaseOffset + prismaticColumnJointFloorInnerVertexOffset + cornerIndex]
                .chartPositionAndCreviceMask = float4(fallbackInnerFloor, 1.0);
            vertexBuffer[vertexBaseOffset + prismaticColumnJointFloorOuterVertexOffset + cornerIndex]
                .chartPositionAndCreviceMask = float4(fallbackOuterFloor, 1.0);
        }
    }

    // Populate per-column mineral variation & bounding sphere metadata.
    const float albedoHash = hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 67, inputs.cellCoordinate.y),
                                                        inputs.planetSeed ^ 0x414C4231u);
    const float tintHash = hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 71, inputs.cellCoordinate.y),
                                                      inputs.planetSeed ^ 0x54494E54u);
    const float freshnessHash = hashPrismaticCellUnitFloat(int3(inputs.cellCoordinate.x, 83, inputs.cellCoordinate.y),
                                                           inputs.planetSeed ^ 0x46525348u);

    instanceRecordOut.cellCoordinateAndMatterClass = int4(
        inputs.cellCoordinate.x, inputs.cellCoordinate.y, int(inputs.matterClass), int(prismaticColumnInstanceFlagActive));
    instanceRecordOut.crownCenterAndRadiusMeters = float4(
        inputs.columnCrownChartXZ.x, inputs.columnCrownElevationMeters, inputs.columnCrownChartXZ.y,
        max(maximumHorizontalRadiusMeters + totalColumnDepthMeters * 0.5, 1.5));
    instanceRecordOut.opticalVariationParameters = float4(
        lerp(0.78, 1.32, albedoHash), lerp(-0.85, 0.75, tintHash), freshnessHash, saturate(inputs.activeWeight));
    instanceRecordOut.baseLinearAlbedoAndRoughness = float4(inputs.baseLinearAlbedoRgb, inputs.baseRoughness);
    return true;
}
