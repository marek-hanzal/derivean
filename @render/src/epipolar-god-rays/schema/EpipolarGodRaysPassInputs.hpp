#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <optional>

namespace derivean::render::epipolarGodRays {

// Non-owning frame inputs required to run the 4-pass Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays pipeline
// and composite linear HDR shafts additively onto the active internal-resolution scene target.
struct EpipolarGodRaysPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* activeSceneColorTarget = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUTexture* virtualShadowPhysicalAtlasTexture = nullptr;
    SDL_GPUBuffer* virtualShadowPageTableBuffer = nullptr;
    const virtualShadowMaps::VirtualShadowMapUniforms* virtualShadowMapUniforms = nullptr;
    SDL_GPUTexture* surfaceLightingClipmapHeightTexture = nullptr;
    SDL_GPUSampler* surfaceLightingClipmapSampler = nullptr;
    SDL_GPUTexture* atmosphereDirectTransmittanceTexture = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    std::optional<SDL_Rect> activeSceneViewport{};
    bool virtualShadowMapActive = false;
    bool surfaceClipmapActive = false;
    bool atmosphereTransmittanceLookupActive = false;
    bool useLinearHdrPipeline = true;
    SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    bool clayGeometryMode = false;
    bool enqueueAsyncTelemetryReadback = true;
    // Optional non-owning transient work buffers provided by the Render-Graph TransientGpuResourcePool.
    SDL_GPUBuffer* externalSliceEndpointsBuffer = nullptr;
    SDL_GPUBuffer* externalRaymarchWorkListBuffer = nullptr;
    // Optional 2-channel Beer Volumetric Shadow Map storage buffer (#805).
    SDL_GPUBuffer* volumetricBeerShadowBuffer = nullptr;
};

} // namespace derivean::render::epipolarGodRays
