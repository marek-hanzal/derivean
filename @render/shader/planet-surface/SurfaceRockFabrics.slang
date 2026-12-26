// Strike-rotated 8-azimuth dyadic rational plane tables, safe-float geological structure unpacking, and band-limited
// 2D cellular polygonal salt crust for rebase-invariant anisotropic rock micro-fabrics (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

struct UnpackedGeologicalStructure {
    float2 strikeChartUnit;
    float sedimentaryBeddingWeight;
    float columnarBasaltWeight;
    float metamorphicFoliationWeight;
    float evaporitePolygonsWeight;
    float strikeCoherence;
    float beddingDipRadians;
    uint dominantLithologyFamily;
    float glacialBlueIceShare;
    uint soilRegime;
    bool layeredSurfaceEnabled;
    bool rockRoofVegetationEnabled;
};

struct StrikeAzimuthSectorBlend {
    uint firstIndex;
    uint secondIndex;
    float blendWeight;
};

struct EvaporitePolygonSample {
    float3 ridgeGradientChart;
    float albedoMultiplier;
    float unresolvedVariance;
};

// Eight-azimuth (0..157.5 deg) dyadic integer horizontal directions preserving bit-exact uint32 rebase invariance.
static const int2 dyadicStrikeHorizontalVectors[8] = {
    int2(12, 0),  int2(11, 5),  int2(8, 8),   int2(5, 11),
    int2(0, 12),  int2(-5, 11), int2(-8, 8),  int2(-11, 5),
};

// Exact 120-degree hexagonal basalt column joint normal triads rotated across all 8 strike azimuths (~86.4 deg plunge).
static const int2 dyadicColumnarBasaltAxisOne[8] = {
    int2(16, 0),  int2(15, 6),  int2(11, 11), int2(6, 15),
    int2(0, 16),  int2(-6, 15), int2(-11, 11), int2(-15, 6),
};
static const int2 dyadicColumnarBasaltAxisTwo[8] = {
    int2(-8, 14), int2(-13, 10), int2(-15, 4), int2(-16, -2),
    int2(-14, -8), int2(-10, -13), int2(-4, -15), int2(2, -16),
};
static const int2 dyadicColumnarBasaltAxisThree[8] = {
    int2(-8, -14), int2(-2, -16), int2(4, -15), int2(10, -13),
    int2(14, -8), int2(16, -2), int2(15, 4), int2(13, 10),
};

UnpackedGeologicalStructure unpackGeologicalStructure(float4 packedWord) {
    UnpackedGeologicalStructure result;
    result.strikeChartUnit = float2(1.0, 0.0);
    result.sedimentaryBeddingWeight = 0.0;
    result.columnarBasaltWeight = 0.0;
    result.metamorphicFoliationWeight = 0.0;
    result.evaporitePolygonsWeight = 0.0;
    result.strikeCoherence = 0.0;
    result.beddingDipRadians = 0.0;
    result.dominantLithologyFamily = 0u;
    result.glacialBlueIceShare = 0.0;
    result.soilRegime = 0u;
    result.layeredSurfaceEnabled = false;
    result.rockRoofVegetationEnabled = false;
    const uint fabricBits = asuint(packedWord.z);
    const uint coherenceDipBits = asuint(packedWord.w);
    if ((fabricBits & 0x20000000u) == 0u || (coherenceDipBits & 0x20000000u) == 0u) {
        return result;
    }
    const float strikeLength = length(packedWord.xy);
    if (strikeLength > 1.0e-4) {
        result.strikeChartUnit = packedWord.xy / strikeLength;
    }
    const float inverseSixBit = 1.0 / 63.0;
    const float inverseTwelveBit = 1.0 / 4095.0;
    result.sedimentaryBeddingWeight = float(fabricBits & 63u) * inverseSixBit;
    result.columnarBasaltWeight = float((fabricBits >> 6u) & 63u) * inverseSixBit;
    result.metamorphicFoliationWeight = float((fabricBits >> 12u) & 63u) * inverseSixBit;
    result.evaporitePolygonsWeight = float((fabricBits >> 18u) & 63u) * inverseSixBit;
    result.strikeCoherence = float(coherenceDipBits & 4095u) * inverseTwelveBit;
    result.beddingDipRadians = float((coherenceDipBits >> 12u) & 4095u) * inverseTwelveBit * 1.5707963;
    result.dominantLithologyFamily = min((fabricBits >> 24u) & 7u, 5u);
    result.glacialBlueIceShare = float((fabricBits >> 27u) & 3u) * (1.0 / 3.0);
    result.soilRegime = min((coherenceDipBits >> 24u) & 7u, 6u);
    result.layeredSurfaceEnabled = ((coherenceDipBits >> 27u) & 1u) != 0u;
    result.rockRoofVegetationEnabled = ((coherenceDipBits >> 28u) & 1u) != 0u;
    return result;
}

// Resolves bracketing azimuth indices and C1-continuous Hermite blend weight for 180-degree nematic strike invariance.
StrikeAzimuthSectorBlend resolveStrikeAzimuthSectorBlend(float2 strikeChartUnit) {
    float azimuthRadians = atan2(strikeChartUnit.y, strikeChartUnit.x);
    if (azimuthRadians < 0.0) {
        azimuthRadians += 3.14159265;
    }
    const float sector = azimuthRadians * (8.0 / 3.14159265);
    const float sectorFloor = floor(sector);
    const float rawBlend = saturate(sector - sectorFloor);
    StrikeAzimuthSectorBlend result;
    result.firstIndex = uint(int(sectorFloor)) & 7u;
    result.secondIndex = (result.firstIndex + 1u) & 7u;
    result.blendWeight = rawBlend * rawBlend * (3.0 - 2.0 * rawBlend);
    return result;
}

// Band-limited 2D cellular evaporite salt-crust pressure ridges (~3.2 m diameter, bit-exact uint32 rebase invariant)
// with Toksvig unresolved slope variance handoff on flat dry playas (Warren 2010; Toksvig 2005; docs/credits.md).
EvaporitePolygonSample evaluateEvaporiteSaltPolygons(uint3 biasedVoxelCell, float3 voxelFraction,
    float effectiveFootprintMeters, float eyeDistanceMeters, float surfaceUpwardCosine, float evaporiteWeight,
    float snowIceCover, float wetness) {
    EvaporitePolygonSample result = {float3(0.0, 0.0, 0.0), 1.0, 0.0};
    const float flatPlayaMask = evaporiteWeight * smoothstep(0.68, 0.90, surfaceUpwardCosine) *
                                (1.0 - smoothstep(0.08, 0.35, snowIceCover)) * (1.0 - 0.75 * wetness);
    if (flatPlayaMask <= 1.0e-3) return result;

    const float activeWeight = flatPlayaMask * (1.0 - smoothstep(0.16, 0.55, effectiveFootprintMeters)) *
                               (1.0 - smoothstep(140.0, 320.0, eyeDistanceMeters));
    const float rootMeanSquareRidgeSlope = 0.14 * flatPlayaMask;
    result.unresolvedVariance = rootMeanSquareRidgeSlope * rootMeanSquareRidgeSlope *
                                max(1.0 - activeWeight * activeWeight, 0.0);
    if (activeWeight <= 1.0e-3) return result;

    // Exact dyadic split: numerator = 5, shiftBits = 6 -> 64/5 = 12.8 voxels = 3.2 m salt-polygon cell diameter.
    const uint numerator = 5u;
    const uint shiftBits = 6u;
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseDenominator = 1.0 / float(1u << shiftBits);
    const uint2 cellEastSouth = biasedVoxelCell.xz;
    const uint2 scaledRemainder = (cellEastSouth & remainderMask) * numerator;
    const uint2 baseCell = (cellEastSouth >> shiftBits) * numerator + (scaledRemainder >> shiftBits) + uint2(317u, 853u);
    const float2 localOffset =
        float2(scaledRemainder & remainderMask) * inverseDenominator +
        voxelFraction.xz * (float(numerator) * inverseDenominator);
    const float2 floorOffset = floor(localOffset);
    const uint2 originCell = baseCell + asuint(int2(floorOffset));
    const float2 fraction = localOffset - floorOffset;

    float closestSquared = 10.0;
    float secondSquared = 10.0;
    float2 closestDelta = float2(0.0, 0.0);
    float2 secondDelta = float2(0.0, 0.0);
    for (int offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        for (int offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const uint2 neighborCell = originCell + asuint(int2(offsetEast, offsetSouth));
            const float jitterEast = 0.18 + 0.64 * surfaceGrainHash(uint3(neighborCell.x, neighborCell.y, 419u));
            const float jitterSouth = 0.18 + 0.64 * surfaceGrainHash(uint3(neighborCell.x, neighborCell.y, 947u));
            const float2 delta = float2(float(offsetEast) + jitterEast, float(offsetSouth) + jitterSouth) - fraction;
            const float distanceSquared = dot(delta, delta);
            if (distanceSquared < closestSquared) {
                secondSquared = closestSquared;
                secondDelta = closestDelta;
                closestSquared = distanceSquared;
                closestDelta = delta;
            } else if (distanceSquared < secondSquared) {
                secondSquared = distanceSquared;
                secondDelta = delta;
            }
        }
    }

    const float2 bisectorDifference = secondDelta - closestDelta;
    const float bisectorLength = max(length(bisectorDifference), 1.0e-4);
    const float2 bisectorUnit = bisectorDifference / bisectorLength;
    const float edgeDistance = 0.5 * dot(closestDelta + secondDelta, bisectorUnit);
    const float ridgeHalfWidth = clamp(max(0.075, 0.45 * effectiveFootprintMeters / 3.2), 0.075, 0.22);
    const float normalizedEdge = saturate(edgeDistance / ridgeHalfWidth);
    const float ridgeProfile = (1.0 - normalizedEdge) * (1.0 - normalizedEdge) * (1.0 + 2.0 * normalizedEdge);
    const float ridgeSlope = 6.0 * normalizedEdge * (1.0 - normalizedEdge) / ridgeHalfWidth;
    const float2 slopeEastSouth = bisectorUnit * (ridgeSlope * 0.055 * activeWeight);
    result.ridgeGradientChart = float3(slopeEastSouth.x, 0.0, slopeEastSouth.y);
    result.albedoMultiplier = 1.0 + 0.075 * ridgeProfile * activeWeight;
    return result;
}
