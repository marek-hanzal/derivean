#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::fluidContinuum {

// Maximum number of data-driven continuum fluid material rows uploaded to GPU shaders.
inline constexpr std::uint32_t maximumFluidMaterialRowCount = 8U;

// Canonical data-driven fluid material table row indices (evaluated uniformly by continuous physical laws).
inline constexpr std::uint32_t diluteAqueousFluidRowIndex = 0U;
inline constexpr std::uint32_t sedimentLadenSuspensionRowIndex = 1U;
inline constexpr std::uint32_t viscoplasticSlurryRowIndex = 2U;
inline constexpr std::uint32_t incandescentSilicateMeltRowIndex = 3U;

// Reference physical constants (SI units).
inline constexpr double standardSurfaceGravityMetersPerSecondSquared = 9.80665;
inline constexpr double defaultFluidRefractiveIndex = 1.333;
// Daimon & Masumura (2007), Applied Optics 46(18), Table 2 (20 deg C distilled water):
// n(460 nm) ~= 1.3385, n(532 nm) ~= 1.3350, n(656 nm) ~= 1.3311 -> half-spread ~= 0.0037 around green.
inline constexpr double defaultFluidChromaticDispersionHalfSpread = 0.0037;
inline constexpr double defaultFluidSurfaceTensionNewtonsPerMeter = 0.0728;
inline constexpr double defaultFluidDensityKilogramsPerCubicMeter = 1'000.0;

// Papanastasiou (1987) exponential stress-growth regularization parameter [s] for Bingham viscoplastic flows.
inline constexpr double papanastasiouRegularizationExponentSeconds = 25.0;
inline constexpr double minimumRegularizedStrainRatePerSecond = 1.0e-4;
inline constexpr double maximumDynamicViscosityPascalSeconds = 1.0e7;

// McCowan (1894) / Miche (1944) shallow-water depth-limited breaking wave height-to-depth ratio (H_max / h).
inline constexpr double depthLimitedWaveBreakingHeightToDepthRatio = 0.78;

// Solar angular diameter [rad] regularizing caustic cusp intensity so finite solar disc prevents singular spikes.
inline constexpr double referenceSolarAngularDiameterRadians = 0.0093;

// Unified Multi-Scale GPU Fluid Pipeline geometric capacities (Layer A clipmap, Layer B 3D PBF/MLS-MPM, #724 wavelets).
inline constexpr std::uint32_t shallowWaterClipmapRingCount = 3U;
inline constexpr std::uint32_t shallowWaterClipmapCellsPerSide = 256U;
inline constexpr std::uint32_t shallowWaterClipmapAtlasWidthCells =
    shallowWaterClipmapRingCount * shallowWaterClipmapCellsPerSide;
inline constexpr float shallowWaterRingZeroCellSpacingMeters = 1.0f;
inline constexpr float shallowWaterRingOneCellSpacingMeters = 8.0f;
inline constexpr float shallowWaterRingTwoCellSpacingMeters = 40.0f;

inline constexpr std::uint32_t localThreeDimensionalParticleCapacity = 131'072U;
inline constexpr std::uint32_t localThreeDimensionalGridDimensionEast = 64U;
inline constexpr std::uint32_t localThreeDimensionalGridDimensionUp = 32U;
inline constexpr std::uint32_t localThreeDimensionalGridDimensionSouth = 64U;
inline constexpr std::uint32_t localThreeDimensionalGridTotalNodeCount = localThreeDimensionalGridDimensionEast *
                                                                         localThreeDimensionalGridDimensionUp *
                                                                         localThreeDimensionalGridDimensionSouth;
inline constexpr float localThreeDimensionalGridCellSpacingMeters = 2.0f;
inline constexpr float localThreeDimensionalActiveRadiusMeters = 80.0f;

inline constexpr std::uint32_t shorelineWaveletSpectrumCellsPerSide = 128U;
inline constexpr std::uint32_t shorelineWaveletFieldCellsPerSide = 256U;
inline constexpr std::uint32_t shorelineWaveletDirectionBinCount = 8U;
inline constexpr float shorelineWaveletDomainSpanMeters = 512.0f;

inline constexpr std::uint32_t maximumFluidImpulseInjectionsPerStep = 4U;

static_assert(shallowWaterClipmapAtlasWidthCells == 768U);
static_assert(localThreeDimensionalGridTotalNodeCount == 131'072U);

} // namespace derivean::engine::fluidContinuum
