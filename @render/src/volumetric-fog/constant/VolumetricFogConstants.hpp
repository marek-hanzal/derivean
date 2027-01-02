#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::volumetricFog {

// Canonical Frostbite / Wronski exponential-depth frustum-aligned 3D froxel grid dimensions (160x90x64, RGBA16F).
// References: Wronski (SIGGRAPH 2014); Hillaire (SIGGRAPH 2015, Frostbite); Wolfe et al. (EGSR 2022) (docs/credits.md).
inline constexpr std::uint32_t volumetricFogGridWidthTexels = 160U;
inline constexpr std::uint32_t volumetricFogGridHeightTexels = 90U;
inline constexpr std::uint32_t volumetricFogGridDepthSlices = 64U;
inline constexpr SDL_GPUTextureFormat volumetricFogVolumeTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr std::size_t volumetricFogVolumeBytesPerTexel = 8ULL;

inline constexpr std::size_t volumetricFogSingleVolumeBytes =
    static_cast<std::size_t>(volumetricFogGridWidthTexels) * static_cast<std::size_t>(volumetricFogGridHeightTexels) *
    static_cast<std::size_t>(volumetricFogGridDepthSlices) * volumetricFogVolumeBytesPerTexel;

// Two ping-pong 160x90x64 RGBA16F volumes serve both temporal per-froxel history and the front-to-back integrated
// frustum volume (Pass 1 writes frame N per-froxel into writeIndex; Pass 2 integrates writeIndex into readIndex).
inline constexpr std::size_t volumetricFogPingPongVolumeCount = 2U;

// 64x64x64 R8_UNORM Spatiotemporal Blue Noise (STBN) lookup volume (256 KiB) for 1-sample froxel depth jitter.
inline constexpr std::uint32_t spatiotemporalBlueNoiseDimension = 64U;
inline constexpr SDL_GPUTextureFormat spatiotemporalBlueNoiseTextureFormat = SDL_GPU_TEXTUREFORMAT_R8_UNORM;
inline constexpr std::size_t spatiotemporalBlueNoiseVolumeBytes =
    static_cast<std::size_t>(spatiotemporalBlueNoiseDimension) *
    static_cast<std::size_t>(spatiotemporalBlueNoiseDimension) *
    static_cast<std::size_t>(spatiotemporalBlueNoiseDimension);

// Exponential depth slice bounds [m]: 36 of 64 slices lie inside [0.25, 20.0] m (~0.3 m spacing near player),
// handing off smoothly across [400, 600] m into the 8-band spectral Aerial Perspective volume.
inline constexpr float volumetricFogNearPlaneMeters = 0.25f;
inline constexpr float volumetricFogFarPlaneMeters = 600.0f;
inline constexpr float volumetricFogHandoffStartMeters = 400.0f;
inline constexpr float volumetricFogHandoffEndMeters = 600.0f;
inline constexpr float volumetricFogDefaultDropletDiameterMicrometers = 10.0f;

// Temporal reprojection exponential moving average bounds (stationary alpha = 0.08 -> ~12-20x effective sampling).
inline constexpr float volumetricFogBaseTemporalBlendAlpha = 0.08f;
inline constexpr float volumetricFogMaximumTemporalDisplacementMeters = 8.0f;
inline constexpr float volumetricFogMinimumTemporalLookDirectionCosine = 0.996f;
inline constexpr float volumetricFogMinimumTemporalSunDirectionCosine = 0.998f;
inline constexpr float volumetricFogMaximumTemporalClockJumpSeconds = 5.0f;

// Active dynamic local volumetric lights (flashlight, incandescent bolides, glowing plumes, flares, lightning).
inline constexpr std::uint32_t volumetricFogMaximumLocalLights = 32U;

// Exact divisor thread-group dimensions for zero wasted boundary lanes on 160x90x64 (192 threads = 6x32 warps).
inline constexpr std::uint32_t volumetricFogInjectThreadGroupX = 8U;
inline constexpr std::uint32_t volumetricFogInjectThreadGroupY = 6U;
inline constexpr std::uint32_t volumetricFogInjectThreadGroupZ = 4U;
inline constexpr std::uint32_t volumetricFogIntegrateThreadGroupX = 8U;
inline constexpr std::uint32_t volumetricFogIntegrateThreadGroupY = 8U;

// Pass 1 feature flag bitmask shared identically between C++ and Slang.
inline constexpr std::uint32_t volumetricFogFeatureFlagSparseSignedDistanceActive = 1U << 0U;
inline constexpr std::uint32_t volumetricFogFeatureFlagColumnContextClipmapActive = 1U << 1U;
inline constexpr std::uint32_t volumetricFogFeatureFlagVirtualShadowMapActive = 1U << 2U;
inline constexpr std::uint32_t volumetricFogFeatureFlagSurfaceClipmapActive = 1U << 3U;
inline constexpr std::uint32_t volumetricFogFeatureFlagTransmittanceLookupActive = 1U << 4U;
inline constexpr std::uint32_t volumetricFogFeatureFlagRadianceCascadesActive = 1U << 5U;
inline constexpr std::uint32_t volumetricFogFeatureFlagAuroraAmbientActive = 1U << 6U;
inline constexpr std::uint32_t volumetricFogFeatureFlagTemporalHistoryValid = 1U << 7U;
inline constexpr std::uint32_t volumetricFogFeatureFlagCloudShadowActive = 1U << 8U;
inline constexpr std::uint32_t volumetricFogFeatureFlagSolarEclipseActive = 1U << 9U;
inline constexpr std::uint32_t volumetricFogFeatureFlagHierarchicalDepthActive = 1U << 10U;
inline constexpr std::uint32_t volumetricFogFeatureFlagSpatiotemporalJitterEnabled = 1U << 11U;

inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier volumetricFogApplyPipelineCacheIdentifier{
    "volumetric-fog-apply"};

inline constexpr terrain::EmbeddedComputePipelineSpecification volumetricFogInjectPipelineSpecification{
    .resourcePath = "shader/volumetric-fog/InjectVolumetricFogFroxels.comp",
    .readOnlyStorageBufferCount = 6U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 1U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 4U,
    .threadCountX = volumetricFogInjectThreadGroupX,
    .threadCountY = volumetricFogInjectThreadGroupY,
    .threadCountZ = volumetricFogInjectThreadGroupZ,
    .samplerCount = 11U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification volumetricFogIntegratePipelineSpecification{
    .resourcePath = "shader/volumetric-fog/IntegrateVolumetricFogFroxels.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 2U,
    .threadCountX = volumetricFogIntegrateThreadGroupX,
    .threadCountY = volumetricFogIntegrateThreadGroupY,
    .threadCountZ = 1U,
    .samplerCount = 1U,
};

static_assert(volumetricFogGridWidthTexels % volumetricFogInjectThreadGroupX == 0U);
static_assert(volumetricFogGridHeightTexels % volumetricFogInjectThreadGroupY == 0U);
static_assert(volumetricFogGridDepthSlices % volumetricFogInjectThreadGroupZ == 0U);
static_assert(volumetricFogSingleVolumeBytes == 7'372'800ULL);
static_assert(spatiotemporalBlueNoiseVolumeBytes == 262'144ULL);

} // namespace derivean::render::volumetricFog
