// Cohesive shared 16-byte std140 GPU schemas (270 lines) for the unified 7-ring ColumnContextClipmap
// (0.5 m .. 1,048 km), 9x9x9 R16_FLOAT brick atlas mapping, Band A carving envelope, and smooth min/max (Quilez 2013).
#pragma once

static const uint sparseSdfBrickCoreCells = 8u;
static const uint sparseSdfBrickAtlasStride = 9u;
static const uint sparseSdfAtlasBricksX = 40u;
static const uint sparseSdfAtlasBricksY = 40u;
static const uint sparseSdfAtlasBricksZ = 32u;
static const uint sparseSdfTotalBrickSlotCapacity = 51200u;
static const uint sparseSdfIndirectionZSliceStride = 64u;
static const uint sparseSdfRingCount = 4u;
static const uint sparseSdfClipmapRingCount = 7u;
static const uint sparseSdfMaximumHorizons = 16u;
static const uint sparseSdfBrickEmptyAirSentinel = 0xFFFFFFFFu;
static const uint sparseSdfBrickSolidInteriorSentinel = 0xFFFFFFFEu;
static const uint sparseSdfBrickFallbackCoarserSentinel = 0xFFFFFFFDu;
static const uint sparseSdfBrickUnbakedHeightfieldSentinel = 0xFFFFFFFCu;

static const uint sparseSdfColumnFlagHasWater = 1u;
static const uint sparseSdfColumnFlagMoltenPlate = 2u;
static const uint sparseSdfColumnFlagConsolidatedSeaIce = 4u;
static const uint sparseSdfColumnFlagLiveDepositedOverride = 8u;
static const uint sparseSdfColumnFlagHasActiveFluidSurface = 16u;
static const uint sparseSdfColumnFlagIsOpaqueFluid = 32u;
static const uint sparseSdfColumnFlagIsTerrestrialFluid = 64u;
static const uint sparseSdfColumnFlagHasHighEmission = 128u;

static const uint sparseSdfColumnContextCellByteStride = 176u;
static const uint sparseSdfGeologicalStackRecipeByteStride = 240u;

static const uint sparseSdfGridFlagHasColumnarRecipes = 4u;
static const uint sparseSdfGridFlagHasFacetedRecipes = 8u;
static const uint sparseSdfPayloadRingMask = 0xFFu;
static const uint sparseSdfPayloadHeightfieldFallbackFlag = 1u << 8u;
static const uint sparseSdfPayloadSharpAnalyticalFlag = 1u << 9u;
static const uint sparseSdfPayloadBackgroundWasSkyFlag = 1u << 10u;
static const float sparseSdfSharpAnalyticalCutoffMeters = 28.0;
static const float sparseSdfSharpAnalyticalCrossfadeStartMeters = 20.0;
static const float sparseSdfConePretraceMissDistanceMeters = 1.0e9;
static const uint sparseSdfMaximumSharpTileCountPerKind = 131072u;
static const uint sparseSdfSharpPrecomputeValidTag = 1u;
static const uint sparseSdfSharpPrecomputeSmoothTurfTag = 2u;

// Compact 16-byte std140 record for an active 8x8 screen tile needing close-range sharp analytical refinement/resolve.
struct SparseSdfSharpTileRecord {
    uint packedTileCoordinate;
    uint reservedFlags;
    uint pixelMaskLow;
    uint pixelMaskHigh;
};

// Matches C++ SparseSdfGridUniforms (352 bytes, 22 x 16B std140).
struct SparseSdfGridUniforms {
    int4 anchorWorldWholeMetersAndSeedLow;
    float4 anchorWorldFractionAndSeedHigh;
    float4 chartEastWorldAndRadius;
    float4 chartUpWorldAndBandACutout;
    float4 chartSouthWorldAndBandAOuter;
    float4 observerChartAndElapsedSeconds;
    float4 clipmapRingOriginsAndSpacing[7];
    uint4 clipmapDimensionsAndCounts;
    int4 ringBrickOrigin0AndEdge;
    int4 ringBrickOrigin1AndEdge;
    int4 ringBrickOrigin2AndEdge;
    int4 ringBrickOrigin3AndEdge;
    uint4 ringGridDimensions01;
    uint4 ringGridDimensions23;
    uint4 atlasGridDimensionsAndReserved;
    // x = activeMinY - 24 m, y = activeMaxY + 24 m, z = validFlag, w = environmentalLapseRateKelvinPerMeter.
    float4 activeBrickVerticalBoundsAndLapseRate;
};

// Matches C++ GpuColumnContextCell (176 bytes, 11 x 16B std140; unified terrain + fluid + lighting clipmap cell).
struct GpuColumnContextCell {
    float4 elevationAndWater;
    float4 axesChartVectors;
    float4 tectonicAndClimate;
    float4 surficialThicknesses;
    float4 macroCoupling;
    float4 gatesAndExposure;
    float4 fallbackOptics;
    float4 fluidOpticsAndVelocity;
    float4 fluidWaveAndFlow;
    float fluidWetness;
    float waterDepthMeters;
    float strataPhasePrimary;
    float fluidTemperatureKelvin;
    uint packedFluidChannels;
    uint packedMetadata;
    float clipmapSurfaceElevationMeters;
    float clipmapSkinTemperatureKelvin;
};

// Matches C++ GpuGeologicalStackRecipe (240 bytes, 15 x 16B std140).
struct GpuGeologicalStackRecipe {
    float4 pass1TiltAndFold;
    float4 pass1FaultAndStrain;
    float4 pass1UpliftAndMacroWarp;
    float4 pass1WarpMesoMicro;
    float4 pass1Anisotropy;
    float4 pass2Horizons;
    float4 pass2And3Carving;
    float4 pass3OverhangAndArch;
    float4 pass3ArchAndPrecipitate;
    float4 pass4FracturePrimary;
    float4 pass4And5Talus;
    float4 pass5Soil;
    float4 pass5Cryosphere;
    float4 pass4ColumnarCooling;
    float4 pass4FacetedAndMegablocks;
};

// Matches C++ GpuGeologicalHorizon (32 bytes, 2 x 16B std140; pure uint metadata avoids subnormal float flushing).
struct GpuGeologicalHorizon {
    float4 depthThicknessHardnessBrittleness;
    float linearAlbedoRed;
    float linearAlbedoGreen;
    float linearAlbedoBlue;
    uint packedMetadata;
};

// Matches C++ GpuColumnStratigraphyRecord (528 bytes = 16B header + 16 x 32B horizons).
struct GpuColumnStratigraphyRecord {
    uint4 header;
    GpuGeologicalHorizon horizons[16];
};

// Matches C++ SparseSdfBrickBakeJob (32 bytes, 2 x 16B std140).
struct SparseSdfBrickBakeJob {
    int4 brickOriginAndRing;
    uint4 atlasSlotAndFlags;
};

// Matches C++ SparseSdfIndirectionUpdate (16 bytes, std140).
struct SparseSdfIndirectionUpdate {
    uint4 texelCoordinateAndValue;
};

// Matches C++ CollisionBubbleUniforms (32 bytes, 2 x 16B std140).
struct CollisionBubbleUniforms {
    float4 originChartAndSpacingMeters;
    uint4 gridDimensionsAndReserved;
};

float3 computeSparseSdfBrickOriginTextureCoordinate(uint slotIndex) {
    const uint slotX = slotIndex % sparseSdfAtlasBricksX;
    const uint slotY = (slotIndex / sparseSdfAtlasBricksX) % sparseSdfAtlasBricksY;
    const uint slotZ = slotIndex / (sparseSdfAtlasBricksX * sparseSdfAtlasBricksY);
    const float3 brickOriginTexels = float3(
        float(slotX * sparseSdfBrickAtlasStride),
        float(slotY * sparseSdfBrickAtlasStride),
        float(slotZ * sparseSdfBrickAtlasStride));
    return (brickOriginTexels + float3(0.5, 0.5, 0.5)) *
           float3(1.0 / float(sparseSdfAtlasBricksX * sparseSdfBrickAtlasStride),
                  1.0 / float(sparseSdfAtlasBricksY * sparseSdfBrickAtlasStride),
                  1.0 / float(sparseSdfAtlasBricksZ * sparseSdfBrickAtlasStride));
}

float3 computeSparseSdfAtlasTextureCoordinatesFromOrigin(float3 brickOriginTextureCoordinate,
                                                         float3 localCellCoordinate) {
    const float3 clampedLocal = clamp(localCellCoordinate, float3(0.0, 0.0, 0.0), float3(8.0, 8.0, 8.0));
    return brickOriginTextureCoordinate +
           clampedLocal * float3(1.0 / float(sparseSdfAtlasBricksX * sparseSdfBrickAtlasStride),
                                 1.0 / float(sparseSdfAtlasBricksY * sparseSdfBrickAtlasStride),
                                 1.0 / float(sparseSdfAtlasBricksZ * sparseSdfBrickAtlasStride));
}

float3 computeSparseSdfAtlasTextureCoordinates(uint slotIndex, float3 localCellCoordinate) {
    return computeSparseSdfAtlasTextureCoordinatesFromOrigin(
        computeSparseSdfBrickOriginTextureCoordinate(slotIndex), localCellCoordinate);
}

// Smoothly attenuates non-monotonic 3D overhangs/undercuts to 0.0 across horizontal [100..130 m] (strictly BEFORE the
// 135 m cylindrical Band B cutout!) so tall spires evaluate the exact same heightfield across all elevations at the
// Band A <-> Band B handoff with zero vertical slicing or seam.
float computeBandACarvingEnvelope(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float cutoutRadius = grid.chartUpWorldAndBandACutout.w;
    if (cutoutRadius <= 1.0) {
        return 0.0;
    }
    const float2 horizontalDeltaObserver = chartPointMeters.xz - grid.observerChartAndElapsedSeconds.xz;
    const float observerHorizontalDistanceMeters = length(horizontalDeltaObserver);
    const float fadeStart = max(cutoutRadius - 35.0, 40.0);
    const float fadeEnd = max(cutoutRadius - 5.0, fadeStart + 8.0);
    return 1.0 - smoothstep(fadeStart, fadeEnd, observerHorizontalDistanceMeters);
}

// Polynomial smooth minimum / maximum (Quilez 2013; docs/credits.md).
float polynomialSmoothMin(float valueA, float valueB, float blendRadius) {
    const float safeRadius = max(blendRadius, 1.0e-4);
    const float blendFactor = saturate(0.5 + 0.5 * (valueB - valueA) / safeRadius);
    return lerp(valueB, valueA, blendFactor) - safeRadius * blendFactor * (1.0 - blendFactor);
}

float polynomialSmoothMax(float valueA, float valueB, float blendRadius) {
    return -polynomialSmoothMin(-valueA, -valueB, blendRadius);
}

#include "sparse-sdf/SparseSdfClipmapBlending.slang"
#include "sparse-sdf/WorldLockedLatticeNoise3D.slang"

// Exact 32-bit integer-modular world-locked lattice reduction with compile-time-friendly scaleTenths.
void computeExactWorldLockedLatticeCoordinatesFixedTenths(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                          int scaleTenths, out int3 latticeCellOut,
                                                          out float3 latticeFractionOut) {
    const float exactScaleMeters = float(scaleTenths) * 0.1;
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 chartWholeFloat = floor(chartDeltaWorld);
    const int3 wholeMeters = grid.anchorWorldWholeMetersAndSeedLow.xyz + int3(chartWholeFloat);
    const float3 fractionMeters = grid.anchorWorldFractionAndSeedHigh.xyz + (chartDeltaWorld - chartWholeFloat);

    const int3 wholeTenths = wholeMeters * 10;
    int3 baseQuotient = wholeTenths / scaleTenths;
    int3 remainderTenths = wholeTenths - baseQuotient * scaleTenths;
    const int3 negativeMask = int3(remainderTenths.x < 0 ? 1 : 0, remainderTenths.y < 0 ? 1 : 0,
                                   remainderTenths.z < 0 ? 1 : 0);
    baseQuotient -= negativeMask;
    remainderTenths += negativeMask * scaleTenths;

    const float3 remainderMeters = float3(remainderTenths) * 0.1 + fractionMeters;
    const float3 normalizedPosition = remainderMeters / exactScaleMeters;
    const float3 cellAdjustment = floor(normalizedPosition);
    latticeCellOut = baseQuotient + int3(cellAdjustment);
    latticeFractionOut = saturate(normalizedPosition - cellAdjustment);
}

void computeExactWorldLockedLatticeCoordinates(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                               float wavelengthMeters, out int3 latticeCellOut,
                                               out float3 latticeFractionOut) {
    const int scaleTenths = max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1);
    computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, scaleTenths, latticeCellOut,
                                                         latticeFractionOut);
}

float evaluateExactWorldLockedNoiseSignedFixedTenths(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                     int scaleTenths, uint seedSalt) {
    int3 baseCell;
    float3 fraction;
    computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, scaleTenths, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, combinedSeed);
}

float evaluateExactWorldLockedNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                          uint seedSalt) {
    return evaluateExactWorldLockedNoiseSignedFixedTenths(
        grid, chartPointMeters, max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1), seedSalt);
}

float4 evaluateExactWorldLockedNoiseValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                          float wavelengthMeters, uint seedSalt) {
    const float exactScaleMeters = float(max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1)) * 0.1;
    int3 baseCell;
    float3 fraction;
    computeExactWorldLockedLatticeCoordinates(grid, chartPointMeters, exactScaleMeters, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float4 worldResult = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, 1.0 / exactScaleMeters, combinedSeed);
    return float4(worldResult.x, projectWorldGradientToChartSpace(grid, worldResult.yzw));
}
