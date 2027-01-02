#pragma once

#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::radianceCascades {

// Compute threadgroup dimensions matching the Slang shaders in @render/shader/radiance-cascades/.
inline constexpr std::uint32_t radianceSceneProxyThreadGroupSize = 16U;
inline constexpr std::uint32_t radianceCascadeThreadGroupSize = 8U;
inline constexpr std::uint32_t radianceResolveThreadGroupSize = 8U;

// Sannikov (2023-2024) spatial-angular cascade hierarchy parameters:
// Cascade c has probe grid (baseProbeWidth >> c, baseProbeHeight >> c) and angular octahedral grid (4 << c)^2:
//   Cascade 0: 4x4 = 16 full-sphere directions, interval [0.05 m, 2.0 m]
//   Cascade 1: 8x8 = 64 full-sphere directions, interval [2.0 m, 10.0 m]
//   Cascade 2: 16x16 = 256 full-sphere directions, interval [10.0 m, 42.0 m]
//   Cascade 3: 32x32 = 1024 full-sphere directions, interval [42.0 m, 170.0 m]
inline constexpr std::uint32_t radianceCascadeCount = 4U;
inline constexpr std::uint32_t radianceCascadeBaseAngularDimension = 4U;
inline constexpr std::uint32_t radianceCascadeProbeGridAlignment = 1U << (radianceCascadeCount - 1U);
inline constexpr std::uint32_t radianceCascadeTargetBaseProbeSpacingPixels = 8U;
inline constexpr std::uint32_t radianceCascadeMinimumBaseProbesX = 32U;
inline constexpr std::uint32_t radianceCascadeMinimumBaseProbesY = 24U;
inline constexpr std::uint32_t radianceCascadeMaximumBaseProbesX = 160U;
inline constexpr std::uint32_t radianceCascadeMaximumBaseProbesY = 96U;

// Capped scene-proxy pyramid and resolved irradiance extents guaranteeing <= 16 MiB total VRAM up to 4K/Retina.
inline constexpr std::uint32_t radianceSceneProxyMipCount = 4U;
inline constexpr std::uint32_t radianceSceneProxyMaximumWidthPixels = 640U;
inline constexpr std::uint32_t radianceSceneProxyMaximumHeightPixels = 400U;
inline constexpr std::uint32_t radianceResolveFullResolutionPixelBudget = 1280U * 720U;
inline constexpr std::uint32_t radianceResolveMaximumScaledWidthPixels = 960U;
inline constexpr std::uint32_t radianceResolveMaximumScaledHeightPixels = 600U;
inline constexpr std::size_t radianceCascadesMaximumVramBudgetBytes = 16ULL * 1024ULL * 1024ULL;

// Native fp16 (RGBA16F) cascade & irradiance formats + 32-bit float max-depth pyramid for crisp wall occlusion.
inline constexpr SDL_GPUTextureFormat radianceColorTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
inline constexpr SDL_GPUTextureFormat radianceDepthPyramidTextureFormat = SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
inline constexpr std::size_t radianceColorBytesPerTexel = 8U;
inline constexpr std::size_t radianceDepthBytesPerTexel = 4U;

// Feature flag bits matching RadianceCascadesCommon.slang.
inline constexpr std::uint32_t radianceCascadeFlagPreviousSceneColorValid = 1U << 0U;
inline constexpr std::uint32_t radianceCascadeFlagReprojectPreviousColor = 1U << 1U;
inline constexpr std::uint32_t radianceCascadeFlagSurfaceClipmapActive = 1U << 2U;
inline constexpr std::uint32_t radianceCascadeFlagHierarchicalDepthActive = 1U << 3U;
inline constexpr std::uint32_t radianceCascadeFlagIncludeSkyDomeEmission = 1U << 4U;

// Default physical world-space cascade interval lengths [meters] and energy-conserving radiance clamps.
inline constexpr float defaultRadianceCascadeIntervalStartMeters = 0.05f;
inline constexpr float defaultRadianceCascadeBaseIntervalSpanMeters = 1.95f;
inline constexpr float defaultRadianceCascadeGeometricIntervalFactor = 4.0f;
inline constexpr float defaultRadianceCascadeIndirectGain = 1.0f;
inline constexpr float defaultRadianceCascadeMaximumSampleLuminance = 24.0f;
inline constexpr float defaultRadianceCascadePreviousBounceDamping = 0.85f;
inline constexpr float defaultRadianceCascadeFadeStartMeters = 140.0f;
inline constexpr float defaultRadianceCascadeFadeEndMeters = 220.0f;

// Reprojection validity gates preventing stale previous-frame radiance bleed across camera cuts or teleports.
inline constexpr float maximumRadianceReprojectionEyeJumpMeters = 8.0f;
inline constexpr float minimumRadianceReprojectionOrientationCosine = 0.90f;

// Canonical compute pipeline specifications shared by RadianceCascadesRenderer and BuildCanonicalComputePrewarmCatalog.
inline constexpr terrain::EmbeddedComputePipelineSpecification buildRadianceSceneProxyPipelineSpecification{
    .resourcePath = "shader/radiance-cascades/BuildRadianceSceneProxy.comp",
    .readOnlyStorageBufferCount = 2U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 8U,
    .uniformBufferCount = 2U,
    .threadCountX = radianceSceneProxyThreadGroupSize,
    .threadCountY = radianceSceneProxyThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 1U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification traceAndMergeRadianceCascadePipelineSpecification{
    .resourcePath = "shader/radiance-cascades/TraceAndMergeRadianceCascade.comp",
    .readOnlyStorageBufferCount = 2U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 3U,
    .threadCountX = radianceCascadeThreadGroupSize,
    .threadCountY = radianceCascadeThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 5U,
};

inline constexpr terrain::EmbeddedComputePipelineSpecification resolveRadianceCascadesPipelineSpecification{
    .resourcePath = "shader/radiance-cascades/ResolveRadianceCascades.comp",
    .readOnlyStorageBufferCount = 2U,
    .readWriteStorageBufferCount = 0U,
    .readOnlyStorageTextureCount = 0U,
    .readWriteStorageTextureCount = 1U,
    .uniformBufferCount = 2U,
    .threadCountX = radianceResolveThreadGroupSize,
    .threadCountY = radianceResolveThreadGroupSize,
    .threadCountZ = 1U,
    .samplerCount = 1U,
};

} // namespace derivean::render::radianceCascades
