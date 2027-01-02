// Workgroup-shared ColumnContextClipmap elevation+slope tile cache for Sparse SDF brick baking and Jolt collision
// bubble evaluation: cooperatively loads each unique single-ring clipmap texel ONCE into groupshared memory (up to
// 44x44 = 15.1 KiB) so 48-point cliff stencils, gradients, and terrace probes eliminate 15x-60x redundant global loads
// while preserving 100% bit-exact parity across cross-ring blend strips via automatic uncached fallback.
#pragma once

#include "sparse-sdf/SparseSdfCliffDistanceEnvelope.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

static const uint sparseSdfClipmapTileCacheMaximumSide = 44u;
static const uint sparseSdfClipmapTileCacheMaximumTexels = 1936u;

groupshared float2 sharedClipmapElevationAndSlope[sparseSdfClipmapTileCacheMaximumTexels];

struct ClipmapElevationTileCacheHeader {
    bool valid;
    uint ringSide;
    uint ringMask;
    uint ringBase;
    uint2 wrapOrigin;
    int2 tileOriginCell;
    uint2 tileSize;
    float2 ringOriginXZ;
    float spacingMeters;
};

ClipmapElevationTileCacheHeader resolveClipmapElevationTileCacheHeader(SparseSdfGridUniforms grid,
                                                                       float2 workgroupMinimumXZ,
                                                                       float2 workgroupMaximumXZ,
                                                                       float haloRadiusMeters) {
    ClipmapElevationTileCacheHeader header;
    header.valid = false;
    header.ringSide = 2u;
    header.ringMask = 1u;
    header.ringBase = 0u;
    header.wrapOrigin = uint2(0u, 0u);
    header.tileOriginCell = int2(0, 0);
    header.tileSize = uint2(0u, 0u);
    header.ringOriginXZ = float2(0.0, 0.0);
    header.spacingMeters = 1.0;

    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
    const uint activeMinimumValidRing = (grid.clipmapDimensionsAndCounts.w >> 8u) & 0xFu;
    const uint startRing = min(activeMinimumValidRing, ringCount - 1u);
    const float2 boxMinimumXZ = workgroupMinimumXZ - float2(haloRadiusMeters, haloRadiusMeters);
    const float2 boxMaximumXZ = workgroupMaximumXZ + float2(haloRadiusMeters, haloRadiusMeters);

    [unroll]
    for (uint ringIndex = 0u; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        if (ringIndex < startRing || ringIndex >= ringCount) {
            continue;
        }
        const float4 ringDescriptor = grid.clipmapRingOriginsAndSpacing[ringIndex];
        const float spacingMeters = max(ringDescriptor.z, 0.05);
        const float2 minimumLocal = (boxMinimumXZ - ringDescriptor.xy) / spacingMeters;
        const float2 maximumLocal = (boxMaximumXZ - ringDescriptor.xy) / spacingMeters;
        const bool isLastRing = (ringIndex + 1u == ringCount);
        const float minimumInteriorBorder = isLastRing ? 0.0 : 9.501;
        const float maximumInteriorBorder = isLastRing ? (float(ringSide) - 1.001) : (float(ringSide) - 10.501);

        if (minimumLocal.x >= minimumInteriorBorder && minimumLocal.y >= minimumInteriorBorder &&
            maximumLocal.x <= maximumInteriorBorder && maximumLocal.y <= maximumInteriorBorder) {
            const int2 tileOriginCell = int2(floor(minimumLocal));
            const int2 tileMaximumBaseCell = int2(floor(maximumLocal));
            const int2 tileSpan = (tileMaximumBaseCell - tileOriginCell) + int2(2, 2);
            if (tileOriginCell.x >= 0 && tileOriginCell.y >= 0 && tileSpan.x >= 2 && tileSpan.y >= 2 &&
                tileSpan.x <= int(sparseSdfClipmapTileCacheMaximumSide) &&
                tileSpan.y <= int(sparseSdfClipmapTileCacheMaximumSide) &&
                (tileOriginCell.x + tileSpan.x) <= int(ringSide) &&
                (tileOriginCell.y + tileSpan.y) <= int(ringSide)) {
                const uint packedWrap = asuint(ringDescriptor.w);
                header.valid = true;
                header.ringSide = ringSide;
                header.ringMask = ringSide - 1u;
                header.ringBase = ringIndex * ringSide * ringSide;
                header.wrapOrigin = uint2(packedWrap & 0xFFFFu, (packedWrap >> 16u) & 0xFFFFu);
                header.tileOriginCell = tileOriginCell;
                header.tileSize = uint2(uint(tileSpan.x), uint(tileSpan.y));
                header.ringOriginXZ = ringDescriptor.xy;
                header.spacingMeters = spacingMeters;
            }
            return header;
        }
        if (!isLastRing) {
            const float captureUpperBound = float(ringSide) - 2.499;
            const bool disjointFromRing = (maximumLocal.x < 1.499) || (minimumLocal.x > captureUpperBound) ||
                                          (maximumLocal.y < 1.499) || (minimumLocal.y > captureUpperBound);
            if (!disjointFromRing) {
                return header;
            }
        }
    }
    return header;
}

void populateClipmapElevationTileCache(ColumnContextClipmapBuffer clipmapBuffer, ClipmapElevationTileCacheHeader header,
                                       uint linearLocalThreadIndex, uint workgroupThreadCount) {
    const uint totalTexels = header.tileSize.x * header.tileSize.y;
    [loop]
    for (uint linearOffset = linearLocalThreadIndex; linearOffset < totalTexels; linearOffset += workgroupThreadCount) {
        const uint localY = linearOffset / header.tileSize.x;
        const uint localX = linearOffset - localY * header.tileSize.x;
        const uint2 wrappedCell =
            (uint2(header.tileOriginCell + int2(int(localX), int(localY))) + header.wrapOrigin) & header.ringMask;
        const uint cellIndex = header.ringBase + wrappedCell.y * header.ringSide + wrappedCell.x;
        sharedClipmapElevationAndSlope[linearOffset] = loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, cellIndex);
    }
}

float2 sampleTileCachedElevationAndSlope(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                         ClipmapElevationTileCacheHeader header, float2 chartXZ) {
    if (!header.valid) {
        return sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ);
    }
    const float2 local = (chartXZ - header.ringOriginXZ) / header.spacingMeters;
    const int2 baseCell = int2(floor(local));
    const float2 fraction = saturate(local - float2(baseCell));
    const int2 clampedLocalBase = clamp(baseCell - header.tileOriginCell, int2(0, 0), int2(header.tileSize) - int2(2, 2));
    const uint rowZeroOffset = uint(clampedLocalBase.y) * header.tileSize.x + uint(clampedLocalBase.x);
    const uint rowOneOffset = rowZeroOffset + header.tileSize.x;
    const float weight00 = (1.0 - fraction.x) * (1.0 - fraction.y);
    const float weight10 = fraction.x * (1.0 - fraction.y);
    const float weight01 = (1.0 - fraction.x) * fraction.y;
    const float weight11 = fraction.x * fraction.y;
    return sharedClipmapElevationAndSlope[rowZeroOffset] * weight00 +
           sharedClipmapElevationAndSlope[rowZeroOffset + 1u] * weight10 +
           sharedClipmapElevationAndSlope[rowOneOffset] * weight01 +
           sharedClipmapElevationAndSlope[rowOneOffset + 1u] * weight11;
}

float2 sampleTileCachedColumnElevationGradientXZ(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                                 ClipmapElevationTileCacheHeader header, float2 chartXZ,
                                                 float centerElevationMeters) {
    const float sampleStepMeters = 0.5;
    const float eastElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(sampleStepMeters, 0.0)).x;
    const float southElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(0.0, sampleStepMeters)).x;
    return float2((eastElevationMeters - centerElevationMeters) * (1.0 / sampleStepMeters),
                  (southElevationMeters - centerElevationMeters) * (1.0 / sampleStepMeters));
}

float4 sampleTileCachedHorizontalTerraceStepProfile(SparseSdfGridUniforms grid,
                                                    ColumnContextClipmapBuffer clipmapBuffer,
                                                    ClipmapElevationTileCacheHeader header, float2 chartXZ,
                                                    float maximumLipOverhangMeters) {
    if (maximumLipOverhangMeters <= 0.05) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float probeRadiusMeters = clamp(maximumLipOverhangMeters * 1.12, 1.0, 2.35);
    const float eastElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(probeRadiusMeters, 0.0)).x;
    const float westElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ - float2(probeRadiusMeters, 0.0)).x;
    const float southElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(0.0, probeRadiusMeters)).x;
    const float northElevationMeters =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ - float2(0.0, probeRadiusMeters)).x;
    return buildHorizontalTerraceStepProfileFromCardinals(
        eastElevationMeters, westElevationMeters, southElevationMeters, northElevationMeters, probeRadiusMeters);
}

void sampleTileCachedCardinalAtRadius(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                      ClipmapElevationTileCacheHeader header, float2 chartXZ, float radiusMeters,
                                      out float4 elevationsOut, out float4 slopesOut) {
    const float2 east = sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(radiusMeters, 0.0));
    const float2 west = sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(-radiusMeters, 0.0));
    const float2 south = sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(0.0, radiusMeters));
    const float2 north = sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(0.0, -radiusMeters));
    elevationsOut = float4(east.x, west.x, south.x, north.x);
    slopesOut = max(float4(east.y, west.y, south.y, north.y), float4(0.0, 0.0, 0.0, 0.0));
}

void sampleTileCachedDiagonalAtAxisOffset(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                          ClipmapElevationTileCacheHeader header, float2 chartXZ,
                                          float axisOffsetMeters, out float4 elevationsOut, out float4 slopesOut) {
    const float2 southEast =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(axisOffsetMeters, axisOffsetMeters));
    const float2 southWest =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(-axisOffsetMeters, axisOffsetMeters));
    const float2 northEast =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(axisOffsetMeters, -axisOffsetMeters));
    const float2 northWest =
        sampleTileCachedElevationAndSlope(grid, clipmapBuffer, header, chartXZ + float2(-axisOffsetMeters, -axisOffsetMeters));
    elevationsOut = float4(southEast.x, southWest.x, northEast.x, northWest.x);
    slopesOut = max(float4(southEast.y, southWest.y, northEast.y, northWest.y), float4(0.0, 0.0, 0.0, 0.0));
}

ColumnCliffDistanceStencil sampleTileCachedColumnCliffDistanceStencil(SparseSdfGridUniforms grid,
                                                                      ColumnContextClipmapBuffer clipmapBuffer,
                                                                      ClipmapElevationTileCacheHeader header,
                                                                      float2 chartXZ, float centerElevationMeters,
                                                                      float slopeGradient) {
    ColumnCliffDistanceStencil stencil = makeDefaultColumnCliffDistanceStencil(centerElevationMeters, slopeGradient);
    float4 farCardinals;
    float4 farCardinalSlopes;
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 6.5, farCardinals, farCardinalSlopes);
    float4 midCardinals;
    float4 midCardinalSlopes;
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 2.0, midCardinals, midCardinalSlopes);
    if (isColumnCliffStencilFlatPlain(centerElevationMeters, slopeGradient, farCardinals, farCardinalSlopes,
                                      midCardinals, midCardinalSlopes)) {
        stencil.smoothedSlopeGateProfile = float4(0.0, 1.0, 0.0, 1.0);
        return stencil;
    }

    stencil.useMultiRingStencil = true;
    float4 cardinalSlopeZero;
    float4 cardinalSlopeOne;
    float4 cardinalSlopeTwo;
    float4 cardinalSlopeFour;
    float4 cardinalSlopeFive;
    float4 diagonalSlopeZero;
    float4 diagonalSlopeOne;
    float4 diagonalSlopeTwo;
    float4 diagonalSlopeThree;
    float4 diagonalSlopeFour;
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 0.5, stencil.cardinalRingZeroMeters,
                                     cardinalSlopeZero);
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 1.0, stencil.cardinalRingOneMeters,
                                     cardinalSlopeOne);
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 1.5, stencil.cardinalRingTwoMeters,
                                     cardinalSlopeTwo);
    stencil.cardinalRingThreeMeters = midCardinals;
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 2.5, stencil.cardinalRingFourMeters,
                                     cardinalSlopeFour);
    sampleTileCachedCardinalAtRadius(grid, clipmapBuffer, header, chartXZ, 3.5, stencil.cardinalRingFiveMeters,
                                     cardinalSlopeFive);
    stencil.cardinalRingSixMeters = farCardinals;
    sampleTileCachedDiagonalAtAxisOffset(grid, clipmapBuffer, header, chartXZ, 0.5, stencil.diagonalRingZeroMeters,
                                         diagonalSlopeZero);
    sampleTileCachedDiagonalAtAxisOffset(grid, clipmapBuffer, header, chartXZ, 1.0, stencil.diagonalRingOneMeters,
                                         diagonalSlopeOne);
    sampleTileCachedDiagonalAtAxisOffset(grid, clipmapBuffer, header, chartXZ, 1.5, stencil.diagonalRingTwoMeters,
                                         diagonalSlopeTwo);
    sampleTileCachedDiagonalAtAxisOffset(grid, clipmapBuffer, header, chartXZ, 2.0, stencil.diagonalRingThreeMeters,
                                         diagonalSlopeThree);
    sampleTileCachedDiagonalAtAxisOffset(grid, clipmapBuffer, header, chartXZ, 2.5, stencil.diagonalRingFourMeters,
                                         diagonalSlopeFour);
    return finalizeColumnCliffDistanceStencil(stencil, cardinalSlopeZero, cardinalSlopeOne, cardinalSlopeTwo,
                                              midCardinalSlopes, cardinalSlopeFour, cardinalSlopeFive,
                                              farCardinalSlopes, diagonalSlopeZero, diagonalSlopeOne, diagonalSlopeTwo,
                                              diagonalSlopeThree, diagonalSlopeFour);
}
