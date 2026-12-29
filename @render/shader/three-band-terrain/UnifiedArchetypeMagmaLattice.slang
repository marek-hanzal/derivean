// Double-pre-split planetary rational lattice coordinates, 3D SplitMix64 vector noise, pruned 3D Euclidean-bisector
// Voronoi cells, and 555 nm Wien photometric area averaging mirroring CPU InternalMoltenCrustVoronoiField.hpp bit-for-bit.
#pragma once

#include "planet-surface/SurfaceMagmaCrustUint64.slang"

struct UnifiedMagmaVoronoiCellHit {
    float edgeDistanceMeters;
    uint2 cellHash;
    float3 localCellOffsetMeters;
    float3 wallDirectionWorldUnit;
};

int3 euclideanFloorDivideIntegerTriple(int3 numerator, int denominator) {
    int3 quotient = numerator / denominator;
    const int3 remainder = numerator - quotient * denominator;
    if (remainder.x < 0) { quotient.x -= 1; }
    if (remainder.y < 0) { quotient.y -= 1; }
    if (remainder.z < 0) { quotient.z -= 1; }
    return quotient;
}

void resolveRationalLatticeCoordinate(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, int ratioNumerator, int ratioDenominator,
    float targetPeriodMeters, out int3 baseCellOut, out float3 localFractionOut
) {
    const int3 quotient = euclideanFloorDivideIntegerTriple(anchorCellBase, ratioDenominator);
    const int3 remainder = anchorCellBase - quotient * ratioDenominator;
    const int3 integerPart = quotient * ratioNumerator;
    const float3 fractionalSum =
        (float(ratioNumerator) * (float3(remainder) + anchorFractionBase)) / float(ratioDenominator) +
        deltaWorldMeters / targetPeriodMeters;
    const float3 extraFloor = floor(fractionalSum);
    baseCellOut = integerPart + int3(extraFloor);
    localFractionOut = fractionalSum - extraFloor;
}

float3 evaluateUnifiedMagmaVectorNoiseThreeDimensional(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, int ratioNumerator, int ratioDenominator,
    float periodMeters, uint2 seed
) {
    int3 baseCell;
    float3 localFraction;
    resolveRationalLatticeCoordinate(anchorCellBase, anchorFractionBase, deltaWorldMeters, ratioNumerator,
                                     ratioDenominator, periodMeters, baseCell, localFraction);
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

UnifiedMagmaVoronoiCellHit evaluateUnifiedMagmaVoronoiCell(
    int3 anchorCellBase, float3 anchorFractionBase, float3 warpedDeltaWorldMeters, int ratioNumerator,
    int ratioDenominator, float cellScaleMeters, uint2 seed
) {
    int3 baseCell;
    float3 localPosition;
    resolveRationalLatticeCoordinate(anchorCellBase, anchorFractionBase, warpedDeltaWorldMeters, ratioNumerator,
                                     ratioDenominator, cellScaleMeters, baseCell, localPosition);

    const uint2 factorX = uint2(0x7F4A7C15u, 0x9E3779B9u);
    const uint2 factorY = uint2(0x1CE4E5B9u, 0xBF58476Du);
    const uint2 factorZ = uint2(0x133111EBu, 0x94D049BBu);
    const uint2 baseTermX = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.x), factorX);
    const uint2 baseTermY = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.y), factorY);
    const uint2 baseTermZ = multiplyMagmaUint64(signedIntToMagmaUint64(baseCell.z), factorZ);
    const uint2 termsX[3] = {subtractMagmaUint64(baseTermX, factorX), baseTermX, addMagmaUint64(baseTermX, factorX)};
    const uint2 termsY[3] = {subtractMagmaUint64(baseTermY, factorY), baseTermY, addMagmaUint64(baseTermY, factorY)};
    const uint2 termsZ[3] = {subtractMagmaUint64(baseTermZ, factorZ), baseTermZ, addMagmaUint64(baseTermZ, factorZ)};

    const float axisMinimumX[3] = {
        (localPosition.x + 0.14) * (localPosition.x + 0.14), 0.0, (1.14 - localPosition.x) * (1.14 - localPosition.x)};
    const float axisMinimumY[3] = {
        (localPosition.y + 0.14) * (localPosition.y + 0.14), 0.0, (1.14 - localPosition.y) * (1.14 - localPosition.y)};
    const float axisMinimumZ[3] = {
        (localPosition.z + 0.14) * (localPosition.z + 0.14), 0.0, (1.14 - localPosition.z) * (1.14 - localPosition.z)};

    float bestSquaredDistance = 1.0e18;
    float secondSquaredDistance = 1.0e18;
    float3 bestOffset = float3(0.0, 0.0, 0.0);
    float3 secondOffset = float3(1.0, 0.0, 0.0);
    uint2 bestCellHash = seed;

    const int nearIndexX = localPosition.x < 0.5 ? 0 : 2;
    const int nearIndexY = localPosition.y < 0.5 ? 0 : 2;
    const int nearIndexZ = localPosition.z < 0.5 ? 0 : 2;
    const int3 initialProbes[4] = {
        int3(1, 1, 1), int3(nearIndexX, 1, 1), int3(1, nearIndexY, 1), int3(1, 1, nearIndexZ)};
    [unroll]
    for (int probeIndex = 0; probeIndex < 4; ++probeIndex) {
        const int3 cellIndex = initialProbes[probeIndex];
        const uint2 cellHash = advanceMagmaSplitMix64(
            seed ^ termsX[cellIndex.x] ^ termsY[cellIndex.y] ^ termsZ[cellIndex.z]);
        const float3 offset = float3(cellIndex - 1) + (0.50 + 0.36 * magmaHashToSignedTriple(cellHash)) - localPosition;
        const float squaredDistance = dot(offset, offset);
        if (squaredDistance < bestSquaredDistance) {
            secondSquaredDistance = bestSquaredDistance;
            secondOffset = bestOffset;
            bestSquaredDistance = squaredDistance;
            bestOffset = offset;
            bestCellHash = cellHash;
        } else if (squaredDistance < secondSquaredDistance) {
            secondSquaredDistance = squaredDistance;
            secondOffset = offset;
        }
    }

    for (int indexZ = 0; indexZ < 3; ++indexZ) {
        const float minimumZ = axisMinimumZ[indexZ];
        if (minimumZ >= secondSquaredDistance) { continue; }
        const uint2 seedZ = seed ^ termsZ[indexZ];
        for (int indexY = 0; indexY < 3; ++indexY) {
            const float minimumPlaneSquared = minimumZ + axisMinimumY[indexY];
            if (minimumPlaneSquared >= secondSquaredDistance) { continue; }
            const uint2 seedPlane = seedZ ^ termsY[indexY];
            for (int indexX = 0; indexX < 3; ++indexX) {
                if ((indexX == 1 && indexY == 1 && indexZ == 1) ||
                    (indexX == nearIndexX && indexY == 1 && indexZ == 1) ||
                    (indexX == 1 && indexY == nearIndexY && indexZ == 1) ||
                    (indexX == 1 && indexY == 1 && indexZ == nearIndexZ)) {
                    continue;
                }
                if (minimumPlaneSquared + axisMinimumX[indexX] >= secondSquaredDistance) { continue; }
                const uint2 cellHash = advanceMagmaSplitMix64(seedPlane ^ termsX[indexX]);
                const float3 offset = float3(float(indexX - 1), float(indexY - 1), float(indexZ - 1)) +
                                      (0.50 + 0.36 * magmaHashToSignedTriple(cellHash)) - localPosition;
                const float squaredDistance = dot(offset, offset);
                if (squaredDistance < bestSquaredDistance) {
                    secondSquaredDistance = bestSquaredDistance;
                    secondOffset = bestOffset;
                    bestSquaredDistance = squaredDistance;
                    bestOffset = offset;
                    bestCellHash = cellHash;
                } else if (squaredDistance < secondSquaredDistance) {
                    secondSquaredDistance = squaredDistance;
                    secondOffset = offset;
                }
            }
        }
    }

    const float3 separation = secondOffset - bestOffset;
    const float separationLength = length(separation);
    const float3 wallDirectionUnit =
        separationLength > 1.0e-6 ? (separation / separationLength) : float3(1.0, 0.0, 0.0);
    const float normalizedEdge =
        separationLength > 1.0e-6 ? max(0.0, dot(0.5 * (bestOffset + secondOffset), wallDirectionUnit)) : 0.0;
    UnifiedMagmaVoronoiCellHit hit;
    hit.edgeDistanceMeters = normalizedEdge * cellScaleMeters;
    hit.cellHash = bestCellHash;
    hit.localCellOffsetMeters = -bestOffset * cellScaleMeters;
    hit.wallDirectionWorldUnit = wallDirectionUnit;
    return hit;
}

float computeUnifiedMagmaWienMeanKelvin(float crustSkinKelvin, float riftKelvin, float exposedAreaFraction) {
    const float wienVisibleConstantKelvin = 26000.0;
    const float safeRift = max(riftKelvin, 1.0);
    const float safeCrust = clamp(crustSkinKelvin, 1.0, safeRift);
    const float clampedExposed = saturate(exposedAreaFraction);
    if (clampedExposed >= 1.0 - 1.0e-5 || safeCrust >= safeRift - 1.0e-3) { return safeRift; }
    if (clampedExposed <= 1.0e-5) { return safeCrust; }
    const float relativeCrust = exp(max(wienVisibleConstantKelvin * (1.0 / safeRift - 1.0 / safeCrust), -60.0));
    const float effectiveArea = clamp(clampedExposed + (1.0 - clampedExposed) * relativeCrust, 1.0e-12, 1.0);
    const float denominator = 1.0 - (safeRift * log(effectiveArea)) / wienVisibleConstantKelvin;
    return denominator > 1.0e-5 ? clamp(safeRift / denominator, safeCrust, safeRift) : safeCrust;
}
