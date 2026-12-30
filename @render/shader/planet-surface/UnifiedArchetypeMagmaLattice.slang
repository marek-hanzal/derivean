// Double-pre-split planetary rational lattice coordinates, 3D SplitMix64 vector noise, pruned 3D Euclidean-bisector
// Voronoi cells, and 555 nm Wien photometric area averaging mirroring CPU InternalMoltenCrustVoronoiField.hpp bit-for-bit.
#pragma once

#include "planet-surface/SurfaceMagmaLatticeCommon.slang"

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
    return evaluateMagmaSplitMixVectorNoiseThreeDimensional(baseCell, localFraction, seed);
}

UnifiedMagmaVoronoiCellHit evaluateUnifiedMagmaVoronoiCell(
    int3 anchorCellBase, float3 anchorFractionBase, float3 warpedDeltaWorldMeters, int ratioNumerator,
    int ratioDenominator, float cellScaleMeters, uint2 seed
) {
    int3 baseCell;
    float3 localPosition;
    resolveRationalLatticeCoordinate(anchorCellBase, anchorFractionBase, warpedDeltaWorldMeters, ratioNumerator,
                                     ratioDenominator, cellScaleMeters, baseCell, localPosition);

    const MagmaVoronoiLatticeNeighborhood neighborhood =
        buildMagmaVoronoiLatticeNeighborhood(baseCell, localPosition, 0.36);
    const MagmaVoronoiNearestSites sites =
        resolveMagmaVoronoiNearestSites(neighborhood, localPosition, seed, 0.36);

    const float3 separation = sites.secondOffset - sites.bestOffset;
    const float separationLength = length(separation);
    const float3 wallDirectionUnit =
        separationLength > 1.0e-6 ? (separation / separationLength) : float3(1.0, 0.0, 0.0);
    const float normalizedEdge =
        separationLength > 1.0e-6 ? max(0.0, dot(0.5 * (sites.bestOffset + sites.secondOffset), wallDirectionUnit))
                                  : 0.0;
    UnifiedMagmaVoronoiCellHit hit;
    hit.edgeDistanceMeters = normalizedEdge * cellScaleMeters;
    hit.cellHash = sites.bestCellHash;
    hit.localCellOffsetMeters = -sites.bestOffset * cellScaleMeters;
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
