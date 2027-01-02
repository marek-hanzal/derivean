#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::epipolarGodRays {

inline constexpr std::uint32_t epipolarSliceCount = 512U;
inline constexpr std::uint32_t epipolarSampleCount = 256U;
inline constexpr std::uint32_t epipolarTotalSampleCount = epipolarSliceCount * epipolarSampleCount;

inline constexpr std::uint32_t epipolarBuildThreadGroupSize = 256U;
inline constexpr std::uint32_t epipolarRaymarchThreadGroupSize = 64U;
inline constexpr std::uint32_t epipolarInterpolateThreadGroupSize = 64U;
inline constexpr std::uint32_t epipolarMaximumRaymarchSteps = 20U;

inline constexpr float epipolarDefaultMaximumMarchDistanceMeters = 14000.0f;
inline constexpr float epipolarAntisolarMaximumMarchDistanceMeters = 45000.0f;
inline constexpr float epipolarDefaultShaftScatteringGain = 1.0f;
inline constexpr float epipolarAntisolarShaftScatteringGain = 0.36f;
inline constexpr float epipolarBehindCameraCosineCutoff = -0.25f;
inline constexpr float epipolarBehindCameraFadeEndCosine = -0.02f;
inline constexpr float epipolarAntisolarBehindCameraFadeEndCosine = -0.55f;
inline constexpr float epipolarSunHorizonFadeStartSine = -0.05f;
inline constexpr float epipolarSunHorizonFadeEndSine = 0.03f;
inline constexpr float epipolarAntisolarMinimumSunElevationSine = -0.055f;
inline constexpr float epipolarAntisolarLowerFadeEndSine = -0.015f;
inline constexpr float epipolarAntisolarUpperFadeStartSine = 0.08f;
inline constexpr float epipolarAntisolarMaximumSunElevationSine = 0.14f;

inline constexpr std::uint32_t epipolarFlagVirtualShadowActive = 1U << 0U;
inline constexpr std::uint32_t epipolarFlagClipmapActive = 1U << 1U;
inline constexpr std::uint32_t epipolarFlagTransmittanceLookupActive = 1U << 2U;
inline constexpr std::uint32_t epipolarFlagWrapSlices = 1U << 3U;
inline constexpr std::uint32_t epipolarFlagCloudShadowActive = 1U << 4U;
inline constexpr std::uint32_t epipolarFlagSolarEclipseActive = 1U << 5U;
inline constexpr std::uint32_t epipolarFlagAntisolarMode = 1U << 6U;

inline constexpr std::uint32_t epipolarCounterWordCount = 8U;
inline constexpr std::uint32_t epipolarIndirectDispatchByteOffset = 16U;
inline constexpr std::uint32_t epipolarIndirectDispatchAndCountersBytes =
    epipolarCounterWordCount * sizeof(std::uint32_t);
inline constexpr std::size_t epipolarTelemetryRingSlotCount = 3U;

inline constexpr SDL_GPUTextureFormat epipolarDepthTextureFormat = SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
inline constexpr SDL_GPUTextureFormat epipolarInterpolationSourceTextureFormat = SDL_GPU_TEXTUREFORMAT_R16_UINT;
inline constexpr SDL_GPUTextureFormat epipolarScatteringTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;

inline constexpr engine::stringIdentifier::CompileTimeStringIdentifier epipolarCompositePipelineCacheIdentifier{
    "epipolar-god-rays-composite"};

inline constexpr terrain::EmbeddedComputePipelineSpecification epipolarBuildSlicesPipelineSpecification{
    .resourcePath = "shader/epipolar-god-rays/BuildEpipolarSlices.comp",
    .readOnlyStorageBufferCount = 1U,
    .readWriteStorageBufferCount = 3U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 2U,
    .uniformBufferCount = 2U,
    .threadCountX = epipolarBuildThreadGroupSize,
    .threadCountY = 1U,
    .threadCountZ = 1U,
    .samplerCount = 0U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification epipolarRaymarchScatteringPipelineSpecification{
    .resourcePath = "shader/epipolar-god-rays/RaymarchEpipolarScattering.comp",
    .readOnlyStorageBufferCount = 5U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 4U,
    .threadCountX = epipolarRaymarchThreadGroupSize,
    .threadCountY = 1U,
    .threadCountZ = 1U,
    .samplerCount = 4U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification epipolarInterpolateScatteringPipelineSpecification{
    .resourcePath = "shader/epipolar-god-rays/InterpolateEpipolarScattering.comp",
    .readOnlyStorageBufferCount = 0U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 1U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 1U,
    .threadCountX = epipolarInterpolateThreadGroupSize,
    .threadCountY = 1U,
    .threadCountZ = 1U,
    .samplerCount = 2U,
};

} // namespace derivean::render::epipolarGodRays
