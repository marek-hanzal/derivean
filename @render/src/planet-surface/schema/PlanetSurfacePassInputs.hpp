#pragma once

#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class DynamicSurfaceVoxelRenderer;
class HdrBloomPostProcess;
class OceanWaveFieldTextures;
class PlanetWaterSurfaceRenderer;
struct PlanetSurfaceDrawOptions;
struct PlanetSurfacePreparedFrame;
class SpaceSkyTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
class VolumetricPlumeRenderer;

// Non-owning frame inputs required to record the surface geometry, sky, volumetric plume, and HDR bloom passes.
struct PlanetSurfacePassInputs {
    const device::GraphicsDevice* graphicsDevice = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* colorTarget = nullptr;
    SDL_GPUTexture* depthTarget = nullptr;
    SDL_GPUTextureFormat swapchainFormat = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    SDL_GPUGraphicsPipeline* surfacePipeline = nullptr;
    SDL_GPUGraphicsPipeline* skyPipeline = nullptr;
    SDL_GPUGraphicsPipeline* vacuumSkyPipeline = nullptr;
    SDL_GPUGraphicsPipeline* sdrSurfacePipeline = nullptr;
    SDL_GPUGraphicsPipeline* sdrSkyPipeline = nullptr;
    SDL_GPUGraphicsPipeline* sdrVacuumSkyPipeline = nullptr;
    SDL_GPUBuffer* indexBuffer = nullptr;
    const SurfaceGeometryGpuBuffer* staticGeometryBuffer = nullptr;
    const SurfaceGeometryGpuBuffer* dynamicGeometryBuffer = nullptr;
    const SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const SpaceSkyTextures* skyTextures = nullptr;
    const VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    PlanetWaterSurfaceRenderer* waterSurfaceRenderer = nullptr;
    const DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    const VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    HdrBloomPostProcess* hdrBloomPostProcess = nullptr;
    const PlanetSurfacePreparedFrame* preparedFrame = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
