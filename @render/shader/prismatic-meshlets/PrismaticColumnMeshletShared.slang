// Shared constants, std140 GPU schemas, and static topology helpers for procedural 5-7-sided prismatic cooling column
// meshlets shared identically across production @render (Band A Unified Visibility Channel 2) and @catalog.
// References: Aydin & DeGraff (1988); Goehring & Morris (2008); Hetényi et al. (2012) (docs/credits.md).
#pragma once

static const uint prismaticColumnMaximumPolygonSides = 8u;
static const uint prismaticColumnPerimeterVertexCount = 16u;
static const uint prismaticColumnCrossFractureBandCount = 3u;
static const uint prismaticColumnRingCount = 12u;
static const uint prismaticColumnJointFloorInnerVertexOffset = 1u + prismaticColumnRingCount * prismaticColumnPerimeterVertexCount;
static const uint prismaticColumnJointFloorOuterVertexOffset =
    prismaticColumnJointFloorInnerVertexOffset + prismaticColumnMaximumPolygonSides;
static const uint prismaticColumnTotalVertexCount =
    prismaticColumnJointFloorOuterVertexOffset + prismaticColumnMaximumPolygonSides;

static const uint prismaticColumnCapTriangleCount = prismaticColumnPerimeterVertexCount;
static const uint prismaticColumnWallStripCount = prismaticColumnRingCount - 1u;
static const uint prismaticColumnWallTriangleCount =
    prismaticColumnWallStripCount * prismaticColumnPerimeterVertexCount * 2u;
static const uint prismaticColumnJointFloorTriangleCount = prismaticColumnMaximumPolygonSides * 2u;
static const uint prismaticColumnTotalTriangleCount =
    prismaticColumnCapTriangleCount + prismaticColumnWallTriangleCount + prismaticColumnJointFloorTriangleCount;
static const uint prismaticColumnTotalIndexCount = prismaticColumnTotalTriangleCount * 3u;

static const uint prismaticColumnInstanceFlagActive = 1u;

// Matches C++ PrismaticColumnMeshletVertex (16 bytes, std140).
// xyz = chart/world position in meters, w = crevice occlusion mask in [0, 1].
struct PrismaticColumnMeshletVertex {
    float4 chartPositionAndCreviceMask;
};

// Matches C++ PrismaticColumnInstanceRecord (64 bytes, 4 x 16B std140).
struct PrismaticColumnInstanceRecord {
    int4 cellCoordinateAndMatterClass;
    float4 crownCenterAndRadiusMeters;
    float4 opticalVariationParameters;
    float4 baseLinearAlbedoAndRoughness;
};

// Matches C++ PrismaticColumnBuildUniforms (176 bytes, 11 x 16B std140).
struct PrismaticColumnBuildUniforms {
    float4 frustumPlanes[6];
    int4 cellGridOriginAndDimensions;
    float4 observerChartAndMaximumRadiusMeters;
    float4 referenceSpacingAndInnerRadiusMeters;
    uint4 capacityAndPassFlags;
    float4 planetRadiusAndReserved;
};

// Matches SDL_GPUIndexedIndirectDrawCommand (20 bytes = 5 x uint32).
struct PrismaticColumnDrawIndirectCommand {
    uint indexCount;
    uint instanceCount;
    uint firstIndex;
    int vertexOffset;
    uint firstInstance;
};

// Evaluates deterministic stepped crown tier offset matching VolumeStackPrismaticColumns.slang bit-for-bit so
// rendered polygonal tops align to the millimeter with Jolt collision bubble evaluation.
float computePrismaticColumnTierOffsetMeters(int2 cellCoordinate, float stepSpacingMeters, uint planetSeed) {
    uint hashState = uint(cellCoordinate.x) ^ (planetSeed ^ 0x53544550u);
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = (hashState >> 16u) ^ hashState;
    hashState ^= uint(37) * 374761393u;
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = (hashState >> 16u) ^ hashState;
    hashState ^= uint(cellCoordinate.y) * 668265263u;
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = ((hashState >> 16u) ^ hashState) * 0x45D9F3Bu;
    hashState = (hashState >> 16u) ^ hashState;
    const float tierHash = float(hashState & 0x00FFFFFFu) * (1.0 / 16777215.0);
    return (floor(tierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
}

// Returns the 12 exact Voronoi clipping neighbor offsets on the staggered hexagonal lattice (6 Ring-1 neighbors + 6
// sqrt(3) Ring-2 neighbors), mathematically complete for all jitter amplitudes <= 0.16 units.
int2 computeStaggeredHexagonalVoronoiNeighborOffset(int2 centerCell, uint neighborIndex) {
    const int diagonalShift = (centerCell.y & 1) != 0 ? 0 : -1;
    const int2 offsets[12] = {
        int2(1, 0),
        int2(diagonalShift + 1, 1),
        int2(diagonalShift, 1),
        int2(-1, 0),
        int2(diagonalShift, -1),
        int2(diagonalShift + 1, -1),
        int2(diagonalShift + 2, 1),
        int2(0, 2),
        int2(diagonalShift - 1, 1),
        int2(diagonalShift - 1, -1),
        int2(0, -2),
        int2(diagonalShift + 2, -1),
    };
    return offsets[min(neighborIndex, 11u)];
}

bool testPrismaticColumnSphereAgainstFrustum(PrismaticColumnBuildUniforms buildUniforms, float3 eyeRelativeCenterMeters,
                                             float boundingRadiusMeters) {
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = buildUniforms.frustumPlanes[planeIndex];
        if (dot(plane.xyz, eyeRelativeCenterMeters) + plane.w < -boundingRadiusMeters) {
            return false;
        }
    }
    return true;
}
