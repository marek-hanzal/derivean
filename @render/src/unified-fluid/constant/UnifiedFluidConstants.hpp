#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::unifiedFluid {

// Packed 3-ring shallow-water clipmap layout (3 x 256x256 tiles side-by-side -> 768x256 2D texture).
inline constexpr std::uint32_t unifiedFluidShallowWaterRingCount = engine::fluidContinuum::shallowWaterClipmapRingCount;
inline constexpr std::uint32_t unifiedFluidShallowWaterRingCellsPerSide =
    engine::fluidContinuum::shallowWaterClipmapCellsPerSide;
inline constexpr std::uint32_t unifiedFluidShallowWaterAtlasWidthCells =
    engine::fluidContinuum::shallowWaterClipmapAtlasWidthCells;
inline constexpr std::uint32_t unifiedFluidShallowWaterAtlasHeightCells =
    engine::fluidContinuum::shallowWaterClipmapCellsPerSide;

// Fixed-point quantization scales for portable integer atomic accumulation across Metal and Direct3D 12.
inline constexpr float unifiedFluidMassExchangeFixedPointScale = 10'000.0f;
inline constexpr float unifiedFluidGridMassFixedPointScale = 1'000.0f;
inline constexpr float unifiedFluidGridMomentumFixedPointScale = 1'000.0f;

// Local 3D PBF/MLS-MPM particle & Eulerian grid capacities (0..80 m around observer).
inline constexpr std::uint32_t unifiedFluidParticleCapacity =
    engine::fluidContinuum::localThreeDimensionalParticleCapacity;
inline constexpr std::uint32_t unifiedFluidGridDimensionEast =
    engine::fluidContinuum::localThreeDimensionalGridDimensionEast;
inline constexpr std::uint32_t unifiedFluidGridDimensionUp =
    engine::fluidContinuum::localThreeDimensionalGridDimensionUp;
inline constexpr std::uint32_t unifiedFluidGridDimensionSouth =
    engine::fluidContinuum::localThreeDimensionalGridDimensionSouth;
inline constexpr std::uint32_t unifiedFluidGridTotalNodeCount =
    engine::fluidContinuum::localThreeDimensionalGridTotalNodeCount;
inline constexpr float unifiedFluidGridCellSpacingMeters =
    engine::fluidContinuum::localThreeDimensionalGridCellSpacingMeters;

// #724 Shoreline Water Surface Wavelets grid resolutions (Jeschke & Wojtan SIGGRAPH 2018 / SCA 2020).
inline constexpr std::uint32_t unifiedFluidWaveletSpectrumCellsPerSide =
    engine::fluidContinuum::shorelineWaveletSpectrumCellsPerSide;
inline constexpr std::uint32_t unifiedFluidWaveletFieldCellsPerSide =
    engine::fluidContinuum::shorelineWaveletFieldCellsPerSide;
inline constexpr float unifiedFluidWaveletDomainSpanMeters = engine::fluidContinuum::shorelineWaveletDomainSpanMeters;

// Layer C Narrow-Range Bilateral Depth Filter defaults (Truong & Yuksel 2018).
inline constexpr float unifiedFluidDefaultParticleVisualRadiusMeters = 0.28f;
inline constexpr float unifiedFluidDefaultNarrowRangeThresholdMeters = 0.72f;
inline constexpr float unifiedFluidDefaultFilterSpatialSigmaPixels = 3.2f;
inline constexpr std::uint32_t unifiedFluidDefaultFilterRadiusPixels = 6U;

// Counter buffer word layout (16 x uint32 = 64 bytes):
// [0..3]: SDL_GPUIndirectDrawCommand for Layer C particle sphere splatting (vertex_count, instance_count, first_vertex,
// first_instance) [4]: allocatedParticleCursor, [5]: activeParticleCount, [6]: emittedParticleCountThisStep, [7]:
// absorbedParticleCountThisStep [8]: totalShallowWaterVolumeFixedPoint, [9]:
// totalThreeDimensionalParticleVolumeFixedPoint
inline constexpr std::uint32_t unifiedFluidCounterBufferWordCount = 16U;
inline constexpr std::uint32_t unifiedFluidCounterBufferByteSize =
    unifiedFluidCounterBufferWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));

// GPU texture formats.
inline constexpr SDL_GPUTextureFormat unifiedFluidHdrColorFormat = filmicPostProcess::hdrSceneTextureFormat;
inline constexpr SDL_GPUTextureFormat unifiedFluidShallowWaterStateFormat = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT;
inline constexpr SDL_GPUTextureFormat unifiedFluidHalfFourFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat unifiedFluidSingleFloatFormat = SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
inline constexpr SDL_GPUTextureFormat unifiedFluidHalfSingleFormat = SDL_GPU_TEXTUREFORMAT_R16_FLOAT;
inline constexpr SDL_GPUTextureFormat unifiedFluidDepthFormat = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;

// Feature flags bitmask shared between C++ and Slang UnifiedFluidSamplingUniforms.
inline constexpr std::uint32_t unifiedFluidFlagShallowWaterActive = 1U << 0U;
inline constexpr std::uint32_t unifiedFluidFlagShorelineWaveletsActive = 1U << 1U;
inline constexpr std::uint32_t unifiedFluidFlagThreeDimensionalParticlesActive = 1U << 2U;
inline constexpr std::uint32_t unifiedFluidFlagRefractiveCausticsActive = 1U << 3U;
inline constexpr std::uint32_t unifiedFluidFlagUnderwaterGodRaysActive = 1U << 4U;

// Graphics pipeline cache identifiers.
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidSplatDepthPipelineKey{
    "unified-fluid-splat-depth"};
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidSplatThicknessPipelineKey{
    "unified-fluid-splat-thickness"};
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidCompositeNarrowRangePipelineKey{
    "unified-fluid-composite-narrow-range"};
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidSubmergedCausticsPipelineKey{
    "unified-fluid-submerged-caustics"};
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidUnderwaterExtinctionPipelineKey{
    "unified-fluid-underwater-extinction"};
inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier unifiedFluidUnderwaterGodRaysPipelineKey{
    "unified-fluid-underwater-god-rays"};

} // namespace derivean::render::unifiedFluid
