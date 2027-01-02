#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang GpuColumnContextCell (192 bytes, 12 x 16B std140; unified terrain + fluid + lighting clipmap source).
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
    // bits 0..9: recipeIndex, 10..19: stratigraphyIndex, 20..23: fallbackMatterClass[0..3],
    // bits 24..30: columnFlags (7 bits), bit 31: fallbackMatterClass[4] (5-bit class 0..31).
    std::uint32_t packedMetadata = 0U;
    float clipmapSurfaceElevationMeters = 0.0f;
    float clipmapSkinTemperatureKelvin = 288.15f;
    // x = appliedMesoDeltaMeters baked into elevationAndWater.x/.y, y = appliedMesoSlopeDelta baked into .w.
    glm::vec2 mesoElevationAndSlopeDelta{0.0f, 0.0f};
    // Packed IEEE-754 binary16 midpoint residuals [m]: low16 = east (+0.5 cell), high16 = south (+0.5 cell).
    std::uint32_t packedSubcellResidualsEastSouth = 0U;
    // Packed IEEE-754 binary16 center residual [m]: low16 = center (+0.5, +0.5 cell), high16 = reserved.
    std::uint32_t packedSubcellResidualCenterAndReserved = 0U;
};

static_assert(sizeof(GpuColumnContextCell) == 192U && alignof(GpuColumnContextCell) == 16U);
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
static_assert(offsetof(GpuColumnContextCell, mesoElevationAndSlopeDelta) == 176U);
static_assert(offsetof(GpuColumnContextCell, packedSubcellResidualsEastSouth) == 184U);
static_assert(offsetof(GpuColumnContextCell, packedSubcellResidualCenterAndReserved) == 188U);

} // namespace derivean::terrain::sparseSdf
