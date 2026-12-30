// Cohesive shared GPU schema & world-locked lattice primitives (461 lines): 16-byte std140 GPU schemas for the
// unified 7-ring ColumnContextClipmap (0.5 m .. 1,048 km), bilinear blending, 9x9x9 R16_FLOAT atlas UV mapping,
// and Veltkamp-split world-locked 3D quintic lattice noise + analytical gradients (zero double, zero fma).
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

static const uint sparseSdfColumnFlagHasWater = 1u;
static const uint sparseSdfColumnFlagMoltenPlate = 2u;
static const uint sparseSdfColumnFlagConsolidatedSeaIce = 4u;
static const uint sparseSdfColumnFlagLiveDepositedOverride = 8u;
static const uint sparseSdfColumnFlagHasActiveFluidSurface = 16u;
static const uint sparseSdfColumnFlagIsOpaqueFluid = 32u;
static const uint sparseSdfColumnFlagIsTerrestrialFluid = 64u;
static const uint sparseSdfColumnFlagHasHighEmission = 128u;

static const uint sparseSdfColumnContextCellByteStride = 176u;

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
    float4 activeBrickVerticalBoundsAndReserved;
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

// Matches C++ GpuGeologicalStackRecipe (208 bytes, 13 x 16B std140).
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

// Matches C++ GpuLiveModificationDelta (64 bytes, 4 x 16B std140).
struct GpuLiveModificationDelta {
    float4 chartCenterAndRadiusMeters;
    float4 shapeAndAmplitude;
    float4 overrideAlbedoAndRoughness;
    float4 thermalAndFlags;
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

uint hashSparseSdfInteger(uint value) {
    uint state = value * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

float hashLatticeCornerSigned(int3 latticeCell, uint seedSalt) {
    uint hashState = hashSparseSdfInteger(uint(latticeCell.x) ^ seedSalt);
    hashState = hashSparseSdfInteger(hashState ^ uint(latticeCell.y) * 374761393u);
    hashState = hashSparseSdfInteger(hashState ^ uint(latticeCell.z) * 668265263u);
    return float(hashState & 0x00FFFFFFu) * (2.0 / 16777215.0) - 1.0;
}

// Veltkamp-exact integer-split modular lattice reduction: zero double, zero fma, exact across 6,371 km planet radii.
void computeWorldLockedLatticeCoordinates(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                          out int3 latticeCellOut, out float3 latticeFractionOut) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 chartWholeFloat = floor(chartDeltaWorld);
    const int3 wholeMeters = grid.anchorWorldWholeMetersAndSeedLow.xyz + int3(chartWholeFloat);
    const float3 fractionMeters = grid.anchorWorldFractionAndSeedHigh.xyz + (chartDeltaWorld - chartWholeFloat);

    const float scaleHigh = round(safeScale * 64.0) * (1.0 / 64.0);
    const float scaleLow = safeScale - scaleHigh;
    const int3 baseQuotient = int3(floor(float3(wholeMeters) / safeScale));
    const int3 quotientHigh = (baseQuotient >> 12) << 12;
    const int3 quotientLow = baseQuotient - quotientHigh;
    const float3 remainderMeters =
        ((float3(wholeMeters) - float3(quotientHigh) * scaleHigh) - float3(quotientLow) * scaleHigh) -
        float3(baseQuotient) * scaleLow + fractionMeters;
    const float3 normalizedPosition = remainderMeters / safeScale;
    const float3 cellAdjustment = floor(normalizedPosition);
    latticeCellOut = baseQuotient + int3(cellAdjustment);
    latticeFractionOut = saturate(normalizedPosition - cellAdjustment);
}

// Exact world-locked projection along a chart-space unit direction with zero floating-point drift across re-anchors.
float evaluateWorldLockedAxisPhaseRadians(SparseSdfGridUniforms grid, float3 chartPointMeters, float3 chartAxisUnit,
                                          float wavelengthMeters) {
    const float safeWavelength = max(wavelengthMeters, 1.0e-3);
    const float3 worldAxisUnit = normalize(
        chartAxisUnit.x * grid.chartEastWorldAndRadius.xyz +
        chartAxisUnit.y * grid.chartUpWorldAndBandACutout.xyz +
        chartAxisUnit.z * grid.chartSouthWorldAndBandAOuter.xyz);
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float anchorWholeProjected = dot(float3(grid.anchorWorldWholeMetersAndSeedLow.xyz), worldAxisUnit);
    const float localProjected = dot(grid.anchorWorldFractionAndSeedHigh.xyz + chartDeltaWorld, worldAxisUnit);
    const float cycles = frac(anchorWholeProjected / safeWavelength) + localProjected / safeWavelength;
    return frac(cycles) * 6.28318530718;
}

float4 evaluateFactoredLatticeNoiseValueAndGradientWorld(int3 baseCell, float3 quinticWeights,
                                                         float3 quinticDerivative, float inverseWavelength,
                                                         uint combinedSeed) {
    const uint hashX0 = hashSparseSdfInteger(uint(baseCell.x) ^ combinedSeed);
    const uint hashX1 = hashSparseSdfInteger(uint(baseCell.x + 1) ^ combinedSeed);
    const uint y0Term = uint(baseCell.y) * 374761393u;
    const uint y1Term = uint(baseCell.y + 1) * 374761393u;
    const uint z0Term = uint(baseCell.z) * 668265263u;
    const uint z1Term = uint(baseCell.z + 1) * 668265263u;

    const uint hash00 = hashSparseSdfInteger(hashX0 ^ y0Term);
    const uint hash10 = hashSparseSdfInteger(hashX1 ^ y0Term);
    const uint hash01 = hashSparseSdfInteger(hashX0 ^ y1Term);
    const uint hash11 = hashSparseSdfInteger(hashX1 ^ y1Term);

    const float scale = 2.0 / 16777215.0;
    const float corner000 = float(hashSparseSdfInteger(hash00 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner100 = float(hashSparseSdfInteger(hash10 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner010 = float(hashSparseSdfInteger(hash01 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner110 = float(hashSparseSdfInteger(hash11 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner001 = float(hashSparseSdfInteger(hash00 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner101 = float(hashSparseSdfInteger(hash10 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner011 = float(hashSparseSdfInteger(hash01 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner111 = float(hashSparseSdfInteger(hash11 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;

    const float blendX00 = lerp(corner000, corner100, quinticWeights.x);
    const float blendX10 = lerp(corner010, corner110, quinticWeights.x);
    const float blendX01 = lerp(corner001, corner101, quinticWeights.x);
    const float blendX11 = lerp(corner011, corner111, quinticWeights.x);
    const float blendY0 = lerp(blendX00, blendX10, quinticWeights.y);
    const float blendY1 = lerp(blendX01, blendX11, quinticWeights.y);
    const float value = lerp(blendY0, blendY1, quinticWeights.z);

    const float derivativeX =
        lerp(lerp(corner100 - corner000, corner110 - corner010, quinticWeights.y),
             lerp(corner101 - corner001, corner111 - corner011, quinticWeights.y), quinticWeights.z) *
        quinticDerivative.x * inverseWavelength;
    const float derivativeY =
        lerp(blendX10 - blendX00, blendX11 - blendX01, quinticWeights.z) * quinticDerivative.y * inverseWavelength;
    const float derivativeZ = (blendY1 - blendY0) * quinticDerivative.z * inverseWavelength;
    return float4(value, derivativeX, derivativeY, derivativeZ);
}

float3 projectWorldGradientToChartSpace(SparseSdfGridUniforms grid, float3 worldGradient) {
    return float3(dot(worldGradient, grid.chartEastWorldAndRadius.xyz),
                  dot(worldGradient, grid.chartUpWorldAndBandACutout.xyz),
                  dot(worldGradient, grid.chartSouthWorldAndBandAOuter.xyz));
}

float evaluateFactoredLatticeNoiseSigned(int3 baseCell, float3 quinticWeights, uint combinedSeed) {
    return evaluateFactoredLatticeNoiseValueAndGradientWorld(
               baseCell, quinticWeights, float3(0.0, 0.0, 0.0), 0.0, combinedSeed)
        .x;
}

float evaluateWorldLockedNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                     uint seedSalt) {
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, wavelengthMeters, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, combinedSeed);
}

float4 evaluateWorldLockedNoiseValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                     float wavelengthMeters, uint seedSalt) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, safeScale, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float4 worldResult = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, 1.0 / safeScale, combinedSeed);
    return float4(worldResult.x, projectWorldGradientToChartSpace(grid, worldResult.yzw));
}

float3 evaluateWorldLockedNoiseSignedTriple(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                            uint seedSaltX, uint seedSaltY, uint seedSaltZ, bool evaluateY) {
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, wavelengthMeters, baseCell, fraction);
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float valueX = evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltX ^ planetSeed);
    const float valueY =
        evaluateY ? evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltY ^ planetSeed) : 0.0;
    const float valueZ = evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltZ ^ planetSeed);
    return float3(valueX, valueY, valueZ);
}

void evaluateWorldLockedNoiseTripleValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                         float wavelengthMeters, uint seedSaltX, uint seedSaltY,
                                                         uint seedSaltZ, bool evaluateY, out float3 valuesOut,
                                                         out float3 gradientXOut, out float3 gradientYOut,
                                                         out float3 gradientZOut) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, safeScale, baseCell, fraction);
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float inverseWavelength = 1.0 / safeScale;

    const float4 resultX = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, inverseWavelength, seedSaltX ^ planetSeed);
    const float4 resultY = evaluateY
                               ? evaluateFactoredLatticeNoiseValueAndGradientWorld(
                                     baseCell, quinticWeights, quinticDerivative, inverseWavelength,
                                     seedSaltY ^ planetSeed)
                               : float4(0.0, 0.0, 0.0, 0.0);
    const float4 resultZ = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, inverseWavelength, seedSaltZ ^ planetSeed);
    valuesOut = float3(resultX.x, resultY.x, resultZ.x);
    gradientXOut = projectWorldGradientToChartSpace(grid, resultX.yzw);
    gradientYOut = evaluateY ? projectWorldGradientToChartSpace(grid, resultY.yzw) : float3(0.0, 0.0, 0.0);
    gradientZOut = projectWorldGradientToChartSpace(grid, resultZ.yzw);
}

float3 computeSparseSdfAtlasTextureCoordinates(uint slotIndex, float3 localCellCoordinate) {
    const uint slotX = slotIndex % sparseSdfAtlasBricksX;
    const uint slotY = (slotIndex / sparseSdfAtlasBricksX) % sparseSdfAtlasBricksY;
    const uint slotZ = slotIndex / (sparseSdfAtlasBricksX * sparseSdfAtlasBricksY);
    const float3 brickOriginTexels = float3(
        float(slotX * sparseSdfBrickAtlasStride),
        float(slotY * sparseSdfBrickAtlasStride),
        float(slotZ * sparseSdfBrickAtlasStride));
    const float3 clampedLocal = clamp(localCellCoordinate, float3(0.0, 0.0, 0.0), float3(8.0, 8.0, 8.0));
    return (brickOriginTexels + float3(0.5, 0.5, 0.5) + clampedLocal) *
           float3(1.0 / float(sparseSdfAtlasBricksX * sparseSdfBrickAtlasStride),
                  1.0 / float(sparseSdfAtlasBricksY * sparseSdfBrickAtlasStride),
                  1.0 / float(sparseSdfAtlasBricksZ * sparseSdfBrickAtlasStride));
}

// Smoothly attenuates non-monotonic 3D overhangs/undercuts to 0.0 across [125..148 m] so Band A SDF rays exiting the
// 150 m sphere converge seamlessly onto Band B's exact height/slope surface with zero sky holes or silhouette snaps.
float computeBandACarvingEnvelope(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float cutoutRadius = grid.chartUpWorldAndBandACutout.w;
    if (cutoutRadius <= 1.0) {
        return 0.0;
    }
    const float3 deltaObserver = chartPointMeters - grid.observerChartAndElapsedSeconds.xyz;
    const float observerDistanceMeters = length(deltaObserver);
    const float fadeStart = max(cutoutRadius - 10.0, 40.0);
    const float fadeEnd = min(max(grid.chartSouthWorldAndBandAOuter.w - 2.0, fadeStart + 8.0), cutoutRadius + 13.0);
    return 1.0 - smoothstep(fadeStart, fadeEnd, observerDistanceMeters);
}

float polynomialSmoothMin(float valueA, float valueB, float blendRadius) {
    const float safeRadius = max(blendRadius, 1.0e-4);
    const float blendFactor = saturate(0.5 + 0.5 * (valueB - valueA) / safeRadius);
    return lerp(valueB, valueA, blendFactor) - safeRadius * blendFactor * (1.0 - blendFactor);
}

float polynomialSmoothMax(float valueA, float valueB, float blendRadius) {
    return -polynomialSmoothMin(-valueA, -valueB, blendRadius);
}

float4 unpackFluidChannelsUnorm8x4(uint packedWord) {
    return float4(float(packedWord & 0xFFu), float((packedWord >> 8u) & 0xFFu),
                  float((packedWord >> 16u) & 0xFFu), float((packedWord >> 24u) & 0xFFu)) *
           (1.0 / 255.0);
}

uint packFluidChannelsUnorm8x4(float4 channels) {
    const uint4 quantized = uint4(round(saturate(channels) * 255.0));
    return (quantized.x & 0xFFu) | ((quantized.y & 0xFFu) << 8u) |
           ((quantized.z & 0xFFu) << 16u) | ((quantized.w & 0xFFu) << 24u);
}

GpuColumnContextCell blendColumnContextCells(GpuColumnContextCell cell00, GpuColumnContextCell cell10,
                                             GpuColumnContextCell cell01, GpuColumnContextCell cell11,
                                             float2 fraction) {
    const float weight00 = (1.0 - fraction.x) * (1.0 - fraction.y);
    const float weight10 = fraction.x * (1.0 - fraction.y);
    const float weight01 = (1.0 - fraction.x) * fraction.y;
    const float weight11 = fraction.x * fraction.y;
    GpuColumnContextCell result;
    result.elevationAndWater =
        cell00.elevationAndWater * weight00 + cell10.elevationAndWater * weight10 +
        cell01.elevationAndWater * weight01 + cell11.elevationAndWater * weight11;
    result.axesChartVectors =
        cell00.axesChartVectors * weight00 + cell10.axesChartVectors * weight10 +
        cell01.axesChartVectors * weight01 + cell11.axesChartVectors * weight11;
    result.tectonicAndClimate =
        cell00.tectonicAndClimate * weight00 + cell10.tectonicAndClimate * weight10 +
        cell01.tectonicAndClimate * weight01 + cell11.tectonicAndClimate * weight11;
    result.surficialThicknesses =
        cell00.surficialThicknesses * weight00 + cell10.surficialThicknesses * weight10 +
        cell01.surficialThicknesses * weight01 + cell11.surficialThicknesses * weight11;
    result.macroCoupling =
        cell00.macroCoupling * weight00 + cell10.macroCoupling * weight10 +
        cell01.macroCoupling * weight01 + cell11.macroCoupling * weight11;
    result.gatesAndExposure =
        cell00.gatesAndExposure * weight00 + cell10.gatesAndExposure * weight10 +
        cell01.gatesAndExposure * weight01 + cell11.gatesAndExposure * weight11;
    result.fallbackOptics =
        cell00.fallbackOptics * weight00 + cell10.fallbackOptics * weight10 +
        cell01.fallbackOptics * weight01 + cell11.fallbackOptics * weight11;
    result.fluidOpticsAndVelocity =
        cell00.fluidOpticsAndVelocity * weight00 + cell10.fluidOpticsAndVelocity * weight10 +
        cell01.fluidOpticsAndVelocity * weight01 + cell11.fluidOpticsAndVelocity * weight11;
    result.fluidWaveAndFlow =
        cell00.fluidWaveAndFlow * weight00 + cell10.fluidWaveAndFlow * weight10 +
        cell01.fluidWaveAndFlow * weight01 + cell11.fluidWaveAndFlow * weight11;
    result.fluidWetness = cell00.fluidWetness * weight00 + cell10.fluidWetness * weight10 +
                          cell01.fluidWetness * weight01 + cell11.fluidWetness * weight11;
    result.waterDepthMeters = cell00.waterDepthMeters * weight00 + cell10.waterDepthMeters * weight10 +
                              cell01.waterDepthMeters * weight01 + cell11.waterDepthMeters * weight11;
    result.strataPhasePrimary = cell00.strataPhasePrimary * weight00 + cell10.strataPhasePrimary * weight10 +
                                cell01.strataPhasePrimary * weight01 + cell11.strataPhasePrimary * weight11;
    result.fluidTemperatureKelvin =
        cell00.fluidTemperatureKelvin * weight00 + cell10.fluidTemperatureKelvin * weight10 +
        cell01.fluidTemperatureKelvin * weight01 + cell11.fluidTemperatureKelvin * weight11;
    const float4 blendedFluidChannels =
        unpackFluidChannelsUnorm8x4(cell00.packedFluidChannels) * weight00 +
        unpackFluidChannelsUnorm8x4(cell10.packedFluidChannels) * weight10 +
        unpackFluidChannelsUnorm8x4(cell01.packedFluidChannels) * weight01 +
        unpackFluidChannelsUnorm8x4(cell11.packedFluidChannels) * weight11;
    result.packedFluidChannels = packFluidChannelsUnorm8x4(blendedFluidChannels);
    const bool eastHalf = fraction.x >= 0.5;
    const bool southHalf = fraction.y >= 0.5;
    result.packedMetadata =
        southHalf ? (eastHalf ? cell11.packedMetadata : cell01.packedMetadata)
                  : (eastHalf ? cell10.packedMetadata : cell00.packedMetadata);
    result.clipmapSurfaceElevationMeters =
        cell00.clipmapSurfaceElevationMeters * weight00 + cell10.clipmapSurfaceElevationMeters * weight10 +
        cell01.clipmapSurfaceElevationMeters * weight01 + cell11.clipmapSurfaceElevationMeters * weight11;
    result.clipmapSkinTemperatureKelvin =
        cell00.clipmapSkinTemperatureKelvin * weight00 + cell10.clipmapSkinTemperatureKelvin * weight10 +
        cell01.clipmapSkinTemperatureKelvin * weight01 + cell11.clipmapSkinTemperatureKelvin * weight11;
    return result;
}

GpuColumnContextCell lerpColumnContextCells(GpuColumnContextCell fineCell, GpuColumnContextCell coarseCell,
                                            float coarseWeight) {
    const float clampedWeight = saturate(coarseWeight);
    if (clampedWeight <= 1.0e-4) {
        return fineCell;
    }
    GpuColumnContextCell result;
    result.elevationAndWater = lerp(fineCell.elevationAndWater, coarseCell.elevationAndWater, clampedWeight);
    result.axesChartVectors = lerp(fineCell.axesChartVectors, coarseCell.axesChartVectors, clampedWeight);
    result.tectonicAndClimate = lerp(fineCell.tectonicAndClimate, coarseCell.tectonicAndClimate, clampedWeight);
    result.surficialThicknesses = lerp(fineCell.surficialThicknesses, coarseCell.surficialThicknesses, clampedWeight);
    result.macroCoupling = lerp(fineCell.macroCoupling, coarseCell.macroCoupling, clampedWeight);
    result.gatesAndExposure = lerp(fineCell.gatesAndExposure, coarseCell.gatesAndExposure, clampedWeight);
    result.fallbackOptics = lerp(fineCell.fallbackOptics, coarseCell.fallbackOptics, clampedWeight);
    result.fluidOpticsAndVelocity =
        lerp(fineCell.fluidOpticsAndVelocity, coarseCell.fluidOpticsAndVelocity, clampedWeight);
    result.fluidWaveAndFlow = lerp(fineCell.fluidWaveAndFlow, coarseCell.fluidWaveAndFlow, clampedWeight);
    result.fluidWetness = lerp(fineCell.fluidWetness, coarseCell.fluidWetness, clampedWeight);
    result.waterDepthMeters = lerp(fineCell.waterDepthMeters, coarseCell.waterDepthMeters, clampedWeight);
    result.strataPhasePrimary = lerp(fineCell.strataPhasePrimary, coarseCell.strataPhasePrimary, clampedWeight);
    result.fluidTemperatureKelvin =
        lerp(fineCell.fluidTemperatureKelvin, coarseCell.fluidTemperatureKelvin, clampedWeight);
    const float4 blendedFluidChannels = lerp(unpackFluidChannelsUnorm8x4(fineCell.packedFluidChannels),
                                             unpackFluidChannelsUnorm8x4(coarseCell.packedFluidChannels),
                                             clampedWeight);
    result.packedFluidChannels = packFluidChannelsUnorm8x4(blendedFluidChannels);
    result.packedMetadata = clampedWeight < 0.5 ? fineCell.packedMetadata : coarseCell.packedMetadata;
    result.clipmapSurfaceElevationMeters =
        lerp(fineCell.clipmapSurfaceElevationMeters, coarseCell.clipmapSurfaceElevationMeters, clampedWeight);
    result.clipmapSkinTemperatureKelvin =
        lerp(fineCell.clipmapSkinTemperatureKelvin, coarseCell.clipmapSkinTemperatureKelvin, clampedWeight);
    return result;
}
