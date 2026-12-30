#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::sparseSdf {

// Matches Slang SparseSdfGridUniforms (352 bytes, 22 x 16B std140 aligned, zero bare float3).
struct alignas(16) SparseSdfGridUniforms {
    glm::ivec4 anchorWorldWholeMetersAndSeedLow{0, 0, 0, 0};
    glm::vec4 anchorWorldFractionAndSeedHigh{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 chartEastWorldAndRadius{1.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::vec4 chartUpWorldAndBandACutout{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartSouthWorldAndBandAOuter{0.0f, 0.0f, 1.0f, sparseSdfBandAOuterRadiusMeters};
    glm::vec4 observerChartAndElapsedSeconds{0.0f, 0.0f, 0.0f, 0.0f};
    // xy = originChartMeters (originCell * cellSpacing), z = cellSpacingMeters, w = bit_cast<float>(wrapX | wrapZ<<16).
    std::array<glm::vec4, sparseSdfClipmapRingCount> clipmapRingOriginsAndSpacing{};
    // x = ringGridSide (128), y = ringCount (<=7), z = liveModificationDeltaCount, w = gridFlags | (minValidRing<<8).
    glm::uvec4 clipmapDimensionsAndCounts{sparseSdfClipmapRingSide, sparseSdfClipmapRingCount, 0U, 0U};
    glm::ivec4 ringBrickOrigin0AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin1AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin2AndEdge{0, 0, 0, 0};
    glm::ivec4 ringBrickOrigin3AndEdge{0, 0, 0, 0};
    glm::uvec4 ringGridDimensions01{32U, 24U, 32U, 24U};
    glm::uvec4 ringGridDimensions23{32U, 24U, 40U, 32U};
    glm::uvec4 atlasGridDimensionsAndReserved{sparseSdfAtlasBricksX, sparseSdfAtlasBricksY, sparseSdfAtlasBricksZ,
                                              sparseSdfIndirectionZSliceStride};
    // x = activeBricksMinimumElevationMeters - 24 m, y = activeBricksMaximumElevationMeters + 24 m, z = validFlag.
    glm::vec4 activeBrickVerticalBoundsAndReserved{-1.0e6f, 1.0e6f, 0.0f, 0.0f};
};

// Matches Slang GpuColumnContextCell (176 bytes, 11 x 16B std140; unified terrain + fluid + lighting clipmap source).
struct alignas(16) GpuColumnContextCell {
    // x = solidBedElevationMeters, y = baseMacroElevationMeters, z = fluidSurfaceElevationMeters, w =
    // localSlopeGradient.
    glm::vec4 elevationAndWater{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 axesChartVectors{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 tectonicAndClimate{0.0f, 0.0f, 288.15f, 0.0f};
    glm::vec4 surficialThicknesses{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 macroCoupling{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 gatesAndExposure{1.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 fallbackOptics{0.35f, 0.35f, 0.35f, 0.80f};
    // xyz = fluid optical absorption [1/m], w = flowVelocityMetersPerSecond.
    glm::vec4 fluidOpticsAndVelocity{0.0f, 0.0f, 0.0f, 0.0f};
    // x = oceanSignificantWaveHeightMeters, y = oceanPeakWavePeriodSeconds, zw = dominantWaveOrFlowDirectionChart.
    glm::vec4 fluidWaveAndFlow{0.0f, 0.0f, 1.0f, 0.0f};
    float fluidWetness = 0.0f;
    float waterDepthMeters = 0.0f;
    float strataPhasePrimary = 0.0f;
    float fluidTemperatureKelvin = 288.15f;
    // unorm8x4(fluidMeltFraction, fluidIceCoverFraction, coolingCrustOrAeration, fluidPresence).
    std::uint32_t packedFluidChannels = 0U;
    // bits 0..9: recipeIndex, 10..19: stratigraphyIndex, 20..23: fallbackMatterClass, 24..31: columnFlags.
    std::uint32_t packedMetadata = 0U;
    float clipmapSurfaceElevationMeters = 0.0f;
    float clipmapSkinTemperatureKelvin = 288.15f;
};

// Matches Slang GpuGeologicalStackRecipe (208 bytes, 13 x float4).
struct alignas(16) GpuGeologicalStackRecipe {
    glm::vec4 pass1TiltAndFold{0.0f};
    glm::vec4 pass1FaultAndStrain{0.0f};
    glm::vec4 pass1UpliftAndMacroWarp{0.0f};
    glm::vec4 pass1WarpMesoMicro{0.0f};
    glm::vec4 pass1Anisotropy{0.0f};
    glm::vec4 pass2Horizons{0.0f};
    glm::vec4 pass2And3Carving{0.0f};
    glm::vec4 pass3OverhangAndArch{0.0f};
    glm::vec4 pass3ArchAndPrecipitate{0.0f};
    glm::vec4 pass4FracturePrimary{0.0f};
    glm::vec4 pass4And5Talus{0.0f};
    glm::vec4 pass5Soil{0.0f};
    glm::vec4 pass5Cryosphere{0.0f};
};

// Matches Slang GpuGeologicalHorizon (32 bytes, 2 x 16B std140; pure uint32 metadata avoids subnormal float flushing).
struct alignas(16) GpuGeologicalHorizon {
    glm::vec4 depthThicknessHardnessBrittleness{0.0f, 100.0f, 0.5f, 0.5f};
    float linearAlbedoRed = 0.35f;
    float linearAlbedoGreen = 0.35f;
    float linearAlbedoBlue = 0.35f;
    std::uint32_t packedMetadata = 0U;
};

// Matches Slang GpuColumnStratigraphyRecord (528 bytes = 16B header + 16 x 32B horizons).
struct alignas(16) GpuColumnStratigraphyRecord {
    glm::uvec4 header{0U, 0U, 0U, 0U};
    std::array<GpuGeologicalHorizon, sparseSdfMaximumHorizons> horizons{};
};

// Matches Slang GpuLiveModificationDelta (64 bytes, 4 x float4).
struct alignas(16) GpuLiveModificationDelta {
    glm::vec4 chartCenterAndRadiusMeters{0.0f};
    glm::vec4 shapeAndAmplitude{0.0f};
    glm::vec4 overrideAlbedoAndRoughness{0.0f};
    glm::vec4 thermalAndFlags{0.0f};
};

// Matches Slang SparseSdfBrickBakeJob (32 bytes, 2 x 16B).
struct alignas(16) SparseSdfBrickBakeJob {
    glm::ivec4 brickOriginAndRing{0, 0, 0, 0};
    glm::uvec4 atlasSlotAndFlags{0U, 0U, 0U, 0U};
};

// Matches Slang SparseSdfIndirectionUpdate (16 bytes).
struct alignas(16) SparseSdfIndirectionUpdate {
    glm::uvec4 texelCoordinateAndValue{0U, 0U, 0U, sparseSdfBrickEmptyAirSentinel};
};

// Matches Slang CollisionBubbleUniforms (32 bytes).
struct alignas(16) CollisionBubbleUniforms {
    glm::vec4 originChartAndSpacingMeters{0.0f, 0.0f, 0.0f, 0.5f};
    glm::uvec4 gridDimensionsAndReserved{48U, 32U, 48U, 0U};
};

static_assert(sizeof(SparseSdfGridUniforms) == 352U && alignof(SparseSdfGridUniforms) == 16U);
static_assert(sizeof(GpuColumnContextCell) == 176U && alignof(GpuColumnContextCell) == 16U);
static_assert(offsetof(GpuColumnContextCell, elevationAndWater) == 0U);
static_assert(offsetof(GpuColumnContextCell, fallbackOptics) == 96U);
static_assert(offsetof(GpuColumnContextCell, fluidOpticsAndVelocity) == 112U);
static_assert(offsetof(GpuColumnContextCell, fluidWaveAndFlow) == 128U);
static_assert(offsetof(GpuColumnContextCell, waterDepthMeters) == 148U);
static_assert(offsetof(GpuColumnContextCell, fluidTemperatureKelvin) == 156U);
static_assert(offsetof(GpuColumnContextCell, packedFluidChannels) == 160U);
static_assert(offsetof(GpuColumnContextCell, packedMetadata) == 164U);
static_assert(offsetof(GpuColumnContextCell, clipmapSurfaceElevationMeters) == 168U);
static_assert(offsetof(GpuColumnContextCell, clipmapSkinTemperatureKelvin) == 172U);
static_assert(sizeof(GpuGeologicalStackRecipe) == 208U && alignof(GpuGeologicalStackRecipe) == 16U);
static_assert(sizeof(GpuGeologicalHorizon) == 32U && alignof(GpuGeologicalHorizon) == 16U);
static_assert(sizeof(GpuColumnStratigraphyRecord) == 528U && alignof(GpuColumnStratigraphyRecord) == 16U);
static_assert(sizeof(GpuLiveModificationDelta) == 64U && alignof(GpuLiveModificationDelta) == 16U);
static_assert(sizeof(SparseSdfBrickBakeJob) == 32U && alignof(SparseSdfBrickBakeJob) == 16U);
static_assert(sizeof(SparseSdfIndirectionUpdate) == 16U && alignof(SparseSdfIndirectionUpdate) == 16U);
static_assert(sizeof(CollisionBubbleUniforms) == 32U && alignof(CollisionBubbleUniforms) == 16U);

} // namespace derivean::render::sparseSdf
