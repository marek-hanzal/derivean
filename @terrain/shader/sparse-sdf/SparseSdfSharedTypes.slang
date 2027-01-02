// Shared 16-byte std140 GPU schemas for the unified 9-ring ColumnContextClipmap (0.5 m .. 1,048 km),
// 9x9x9 R16_FLOAT brick atlas mapping, 5-bit fallback matter packing, Band A carving envelope, and smooth min/max.
#pragma once

static const uint sparseSdfBrickCoreCells = 8u;
static const uint sparseSdfBrickAtlasStride = 9u;
static const uint sparseSdfAtlasBricksX = 40u;
static const uint sparseSdfAtlasBricksY = 40u;
static const uint sparseSdfAtlasBricksZ = 32u;
static const uint sparseSdfTotalBrickSlotCapacity = 51200u;
static const uint sparseSdfIndirectionZSliceStride = 64u;
static const uint sparseSdfRingCount = 4u;
static const uint sparseSdfClipmapRingCount = 9u;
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
static const uint sparseSdfColumnFlagsBitMask = 0x7Fu;

uint packColumnFallbackMatterClassBits(uint matterClass) {
    return ((matterClass & 0xFu) << 20u) | (((matterClass >> 4u) & 1u) << 31u);
}

uint unpackColumnFallbackMatterClass(uint packedMetadata) {
    return ((packedMetadata >> 20u) & 0xFu) | ((packedMetadata >> 27u) & 0x10u);
}

static const uint sparseSdfColumnContextCellByteStride = 192u;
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
static const uint sparseSdfSharpPrecomputeValidTag = 1u;
static const uint sparseSdfSharpPrecomputeSmoothTurfTag = 2u;

// Compact 16-byte std140 record for an active 8x8 screen tile needing close-range sharp analytical refinement/resolve.
struct SparseSdfSharpTileRecord {
    uint packedTileCoordinate;
    uint reservedFlags;
    uint pixelMaskLow;
    uint pixelMaskHigh;
};

// Matches C++ SparseSdfGridUniforms (384 bytes, 24 x 16B std140).
struct SparseSdfGridUniforms {
    int4 anchorWorldWholeMetersAndSeedLow;
    float4 anchorWorldFractionAndSeedHigh;
    float4 chartEastWorldAndRadius;
    float4 chartUpWorldAndBandACutout;
    float4 chartSouthWorldAndBandAOuter;
    float4 observerChartAndElapsedSeconds;
    float4 clipmapRingOriginsAndSpacing[9];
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

// Matches C++ GpuColumnContextCell (192 bytes, 12 x 16B std140; unified terrain + fluid + lighting clipmap cell).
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
    float4 mesoElevationAndReserved;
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

// Smoothly attenuates non-monotonic 3D overhangs/undercuts to 0.0 across 3D distance [68..104 m] (strictly BEFORE
// both the 135 m cylindrical Band B cutout AND the +-128 m vertical Ring 3 brick boundary!) so high-altitude views
// never show a localized Band A detail window or bottom-of-brick-box seam cracks.
float computeBandACarvingEnvelope(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float cutoutRadius = grid.chartUpWorldAndBandACutout.w;
    if (cutoutRadius <= 1.0) {
        return 0.0;
    }
    const float3 deltaObserver = chartPointMeters - grid.observerChartAndElapsedSeconds.xyz;
    const float observerThreeDimensionalDistanceMeters = length(deltaObserver);
    const float horizontalFadeEnd = max(cutoutRadius - 5.0, 48.0);
    const float fadeEnd = min(horizontalFadeEnd, 104.0);
    const float fadeStart = max(fadeEnd - 36.0, 40.0);
    return 1.0 - smoothstep(fadeStart, fadeEnd, observerThreeDimensionalDistanceMeters);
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
#include "sparse-sdf/SparseSdfWorldLockedNoise.slang"
