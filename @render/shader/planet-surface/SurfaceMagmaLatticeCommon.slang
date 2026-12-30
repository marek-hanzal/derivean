// Shared SplitMix64 3D lattice vector noise and pruned 3x3x3 Euclidean Voronoi site-ranking primitives reused
// identically across SurfaceMagmaCrustVoronoi.slang and UnifiedArchetypeMagmaLattice.slang.
// References: Steele, Lea, & Flood (2014); Hon et al. (1994); Solomatov (2000) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceMagmaCrustUint64.slang"

struct MagmaVoronoiLatticeNeighborhood {
    uint2 termsX[3];
    uint2 termsY[3];
    uint2 termsZ[3];
    float axisMinimumSquaredX[3];
    float axisMinimumSquaredY[3];
    float axisMinimumSquaredZ[3];
};

struct MagmaVoronoiNearestSites {
    float bestDistanceSquared;
    float secondDistanceSquared;
    float3 bestOffset;
    float3 secondOffset;
    int3 bestCellIndices;
    int3 secondCellIndices;
    uint2 bestCellHash;
};

float3 evaluateMagmaSplitMixVectorNoiseThreeDimensional(int3 baseCell, float3 localFraction, uint2 seed) {
    const float3 smoothFraction = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const uint2 factorX = uint2(0x7F4A7C15u, 0x9E3779B9u);
    const uint2 factorY = uint2(0x1CE4E5B9u, 0xBF58476Du);
    const uint2 factorZ = uint2(0x133111EBu, 0x94D049BBu);
    const uint2 termX0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.x), factorX);
    const uint2 termX1 = addMagmaUint64(termX0, factorX);
    const uint2 termY0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.y), factorY);
    const uint2 termY1 = addMagmaUint64(termY0, factorY);
    const uint2 termZ0 = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.z), factorZ);
    const uint2 termZ1 = addMagmaUint64(termZ0, factorZ);

    const uint2 seedZ0 = seed ^ termZ0;
    const uint2 seedZ1 = seed ^ termZ1;
    const float3 corner000 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY0 ^ termX0));
    const float3 corner100 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY0 ^ termX1));
    const float3 corner010 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY1 ^ termX0));
    const float3 corner110 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ0 ^ termY1 ^ termX1));
    const float3 corner001 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY0 ^ termX0));
    const float3 corner101 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY0 ^ termX1));
    const float3 corner011 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY1 ^ termX0));
    const float3 corner111 = magmaHashToSignedTriple(advanceMagmaSplitMix64(seedZ1 ^ termY1 ^ termX1));

    const float3 blend00 = lerp(corner000, corner100, smoothFraction.x);
    const float3 blend10 = lerp(corner010, corner110, smoothFraction.x);
    const float3 blend01 = lerp(corner001, corner101, smoothFraction.x);
    const float3 blend11 = lerp(corner011, corner111, smoothFraction.x);
    return lerp(lerp(blend00, blend10, smoothFraction.y), lerp(blend01, blend11, smoothFraction.y), smoothFraction.z);
}

MagmaVoronoiLatticeNeighborhood buildMagmaVoronoiLatticeNeighborhood(int3 baseCell, float3 localPosition,
                                                                     float jitterAmplitude) {
    const uint2 factorX = uint2(0x7F4A7C15u, 0x9E3779B9u);
    const uint2 factorY = uint2(0x1CE4E5B9u, 0xBF58476Du);
    const uint2 factorZ = uint2(0x133111EBu, 0x94D049BBu);
    const uint2 baseTermX = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.x), factorX);
    const uint2 baseTermY = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.y), factorY);
    const uint2 baseTermZ = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.z), factorZ);

    const float lowerMargin = 0.50 - jitterAmplitude;
    const float upperLimit = 1.0 + lowerMargin;

    MagmaVoronoiLatticeNeighborhood neighborhood;
    neighborhood.termsX[0] = subtractMagmaUint64(baseTermX, factorX);
    neighborhood.termsX[1] = baseTermX;
    neighborhood.termsX[2] = addMagmaUint64(baseTermX, factorX);
    neighborhood.termsY[0] = subtractMagmaUint64(baseTermY, factorY);
    neighborhood.termsY[1] = baseTermY;
    neighborhood.termsY[2] = addMagmaUint64(baseTermY, factorY);
    neighborhood.termsZ[0] = subtractMagmaUint64(baseTermZ, factorZ);
    neighborhood.termsZ[1] = baseTermZ;
    neighborhood.termsZ[2] = addMagmaUint64(baseTermZ, factorZ);

    const float lowerX = localPosition.x + lowerMargin;
    const float upperX = upperLimit - localPosition.x;
    const float lowerY = localPosition.y + lowerMargin;
    const float upperY = upperLimit - localPosition.y;
    const float lowerZ = localPosition.z + lowerMargin;
    const float upperZ = upperLimit - localPosition.z;
    neighborhood.axisMinimumSquaredX[0] = lowerX * lowerX;
    neighborhood.axisMinimumSquaredX[1] = 0.0;
    neighborhood.axisMinimumSquaredX[2] = upperX * upperX;
    neighborhood.axisMinimumSquaredY[0] = lowerY * lowerY;
    neighborhood.axisMinimumSquaredY[1] = 0.0;
    neighborhood.axisMinimumSquaredY[2] = upperY * upperY;
    neighborhood.axisMinimumSquaredZ[0] = lowerZ * lowerZ;
    neighborhood.axisMinimumSquaredZ[1] = 0.0;
    neighborhood.axisMinimumSquaredZ[2] = upperZ * upperZ;
    return neighborhood;
}

MagmaVoronoiNearestSites resolveMagmaVoronoiNearestSites(MagmaVoronoiLatticeNeighborhood neighborhood,
                                                         float3 localPosition, uint2 seed, float jitterAmplitude) {
    MagmaVoronoiNearestSites sites;
    sites.bestDistanceSquared = 1.0e18;
    sites.secondDistanceSquared = 1.0e18;
    sites.bestOffset = float3(0.0, 0.0, 0.0);
    sites.secondOffset = float3(1.0, 0.0, 0.0);
    sites.bestCellIndices = int3(1, 1, 1);
    sites.secondCellIndices = int3(1, 1, 1);
    sites.bestCellHash = seed;

    const int nearIndexX = localPosition.x < 0.5 ? 0 : 2;
    const int nearIndexY = localPosition.y < 0.5 ? 0 : 2;
    const int nearIndexZ = localPosition.z < 0.5 ? 0 : 2;
    const int3 initialProbes[4] = {
        int3(1, 1, 1), int3(nearIndexX, 1, 1), int3(1, nearIndexY, 1), int3(1, 1, nearIndexZ)};
    [unroll]
    for (int probeIndex = 0; probeIndex < 4; ++probeIndex) {
        const int3 cellIndex = initialProbes[probeIndex];
        const uint2 cellHash = advanceMagmaSplitMix64(
            seed ^ neighborhood.termsX[cellIndex.x] ^ neighborhood.termsY[cellIndex.y] ^
            neighborhood.termsZ[cellIndex.z]);
        const float3 offset =
            float3(cellIndex - 1) + (0.50 + jitterAmplitude * magmaHashToSignedTriple(cellHash)) - localPosition;
        const float distanceSquared = dot(offset, offset);
        if (distanceSquared < sites.bestDistanceSquared) {
            sites.secondDistanceSquared = sites.bestDistanceSquared;
            sites.secondOffset = sites.bestOffset;
            sites.secondCellIndices = sites.bestCellIndices;
            sites.bestDistanceSquared = distanceSquared;
            sites.bestOffset = offset;
            sites.bestCellHash = cellHash;
            sites.bestCellIndices = cellIndex;
        } else if (distanceSquared < sites.secondDistanceSquared) {
            sites.secondDistanceSquared = distanceSquared;
            sites.secondOffset = offset;
            sites.secondCellIndices = cellIndex;
        }
    }

    for (int indexZ = 0; indexZ < 3; ++indexZ) {
        const float minimumZSquared = neighborhood.axisMinimumSquaredZ[indexZ];
        if (minimumZSquared >= sites.secondDistanceSquared) {
            continue;
        }
        const uint2 seedZ = seed ^ neighborhood.termsZ[indexZ];
        for (int indexY = 0; indexY < 3; ++indexY) {
            const float minimumYZSquared = minimumZSquared + neighborhood.axisMinimumSquaredY[indexY];
            if (minimumYZSquared >= sites.secondDistanceSquared) {
                continue;
            }
            const uint2 seedYZ = seedZ ^ neighborhood.termsY[indexY];
            for (int indexX = 0; indexX < 3; ++indexX) {
                if ((indexX == 1 && indexY == 1 && indexZ == 1) ||
                    (indexX == nearIndexX && indexY == 1 && indexZ == 1) ||
                    (indexX == 1 && indexY == nearIndexY && indexZ == 1) ||
                    (indexX == 1 && indexY == 1 && indexZ == nearIndexZ)) {
                    continue;
                }
                if (minimumYZSquared + neighborhood.axisMinimumSquaredX[indexX] >= sites.secondDistanceSquared) {
                    continue;
                }
                const uint2 cellHash = advanceMagmaSplitMix64(seedYZ ^ neighborhood.termsX[indexX]);
                const float3 offset =
                    float3(float(indexX - 1), float(indexY - 1), float(indexZ - 1)) +
                    (0.50 + jitterAmplitude * magmaHashToSignedTriple(cellHash)) - localPosition;
                const float distanceSquared = dot(offset, offset);
                if (distanceSquared < sites.bestDistanceSquared) {
                    sites.secondDistanceSquared = sites.bestDistanceSquared;
                    sites.secondOffset = sites.bestOffset;
                    sites.secondCellIndices = sites.bestCellIndices;
                    sites.bestDistanceSquared = distanceSquared;
                    sites.bestOffset = offset;
                    sites.bestCellHash = cellHash;
                    sites.bestCellIndices = int3(indexX, indexY, indexZ);
                } else if (distanceSquared < sites.secondDistanceSquared) {
                    sites.secondDistanceSquared = distanceSquared;
                    sites.secondOffset = offset;
                    sites.secondCellIndices = int3(indexX, indexY, indexZ);
                }
            }
        }
    }
    return sites;
}
