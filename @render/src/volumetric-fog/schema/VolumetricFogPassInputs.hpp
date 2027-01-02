#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "volumetric-fog/schema/VolumetricFogLocalLight.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <optional>
#include <span>

namespace derivean::render::volumetricFog {

// Non-owning frame inputs required by VolumetricFogRenderer for Pass 1 (Injection & Lighting), Pass 2 (Prefix-Sum
// Integration), and Pass 3 (Fullscreen Depth-Bounded VisBuffer Apply).
struct VolumetricFogPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* activeSceneColorTarget = nullptr;
    SDL_GPUTexture* sceneDepthTexture = nullptr;
    SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t targetWidthPixels = 0U;
    std::uint32_t targetHeightPixels = 0U;
    std::optional<SDL_Rect> activeSceneViewport{};

    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* unjitteredSurfaceUniforms = nullptr;
    const virtualShadowMaps::VirtualShadowMapUniforms* virtualShadowMapUniforms = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    double planetRadiusMeters = 6'371'000.0;
    world::SurfaceFrameIdentity frameIdentity{};

    SDL_GPUTexture* volumetricCloudShapeTexture = nullptr;
    SDL_GPUTexture* volumetricCloudDetailTexture = nullptr;
    SDL_GPUSampler* volumetricCloudNoiseSampler = nullptr;

    SDL_GPUTexture* sparseSignedDistanceBrickAtlasTexture = nullptr;
    SDL_GPUTexture* sparseSignedDistanceIndirectionTexture = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* sparseSignedDistanceGridStateBuffer = nullptr;

    SDL_GPUTexture* virtualShadowPhysicalAtlasTexture = nullptr;
    SDL_GPUBuffer* virtualShadowPageTableBuffer = nullptr;

    SDL_GPUTexture* surfaceLightingClipmapHeightTexture = nullptr;
    SDL_GPUTexture* surfaceLightingClipmapIndirectTexture = nullptr;
    SDL_GPUSampler* surfaceLightingClipmapSampler = nullptr;

    SDL_GPUTexture* atmosphereDirectTransmittanceTexture = nullptr;
    SDL_GPUTexture* radianceCascadesIndirectTexture = nullptr;
    SDL_GPUTexture* hierarchicalDepthPyramidTexture = nullptr;
    std::uint32_t hierarchicalDepthPyramidMipCount = 0U;
    SDL_GPUBuffer* auroraAmbientIrradianceBuffer = nullptr;
    SDL_GPUBuffer* volumetricBeerShadowBuffer = nullptr;

    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> dynamicVoxels{};
    std::span<const engine::seismicMechanics::VolumetricPlumeInstance> volumetricPlumes{};
    std::span<const VolumetricFogLocalLight> explicitLocalLights{};

    float densityMultiplier = 1.0f;
    std::optional<std::uint32_t> blueNoiseFrameIndexOverride{};
    bool sparseSignedDistanceActive = false;
    bool columnContextClipmapActive = false;
    bool virtualShadowMapActive = false;
    bool surfaceClipmapActive = false;
    bool atmosphereTransmittanceLookupActive = false;
    bool radianceCascadesActive = false;
    bool auroraAmbientActive = false;
    bool useLinearHdrPipeline = true;
    bool clayGeometryMode = false;
    bool enableVolumetricFog = true;
};

} // namespace derivean::render::volumetricFog
