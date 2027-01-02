#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "volumetric-fog/schema/VolumetricFogUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>

namespace derivean::render {
namespace unifiedFluid {
class UnifiedFluidPipelineRenderer;
} // namespace unifiedFluid

namespace gpuFluid {

struct GpuFluidTranslucentPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* colorTarget = nullptr;
    SDL_GPUTextureFormat colorTargetFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTexture* depthTarget = nullptr;
    std::uint32_t depthWidthPixels = 0U;
    std::uint32_t depthHeightPixels = 0U;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const world::OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    const world::AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const unifiedFluid::UnifiedFluidPipelineRenderer* unifiedFluidRenderer = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    SDL_GPUBuffer* staticMeshletIndexBuffer = nullptr;
    float nearPlaneMeters = 0.1f;
    float farPlaneMeters = 100000.0f;
    bool useLinearHdrPipeline = false;
    bool preserveDepthAfterPass = false;
    const SDL_Rect* viewport = nullptr;
    // Optional non-owning half-resolution RGBA16F opaque scene copy provided by the Render-Graph
    // TransientGpuResourcePool.
    SDL_GPUTexture* externalOpaqueColorCopyTexture = nullptr;
    // Optional non-owning 128x128 octahedral upper-hemisphere aurora/airglow radiance texture for water reflections.
    SDL_GPUTexture* auroraHemisphereRadianceTexture = nullptr;
    // Optional 2-channel Beer Volumetric Shadow Map storage buffer (#805).
    SDL_GPUBuffer* volumetricBeerShadowBuffer = nullptr;
    // Optional non-owning integrated 160x90x64 RGBA16F volumetric fog volume & apply uniforms for water reflections.
    SDL_GPUTexture* integratedVolumetricFogTexture = nullptr;
    const volumetricFog::VolumetricFogApplyUniforms* volumetricFogApplyUniforms = nullptr;
};

} // namespace gpuFluid
} // namespace derivean::render
