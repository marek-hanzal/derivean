#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <mutex>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager {

inline constexpr device::ShaderLoadSpecification cdlodTerrainDepthOnlyVertexSpecification{
    .resourcePath = "shader/terrain-tile/CdlodTerrainDepthOnly.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 2U,
};

inline constexpr device::ShaderLoadSpecification volumetricTerrainDepthOnlyVertexSpecification{
    .resourcePath = "shader/planet-surface/VolumetricTerrainDepthOnly.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 2U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireCdlodTerrainDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, world::SurfaceDepthPassMode depthPassMode) {
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "terrain-tile-cdlod-minimal",
                                                  cdlodTerrainDepthOnlyVertexSpecification, depthPassMode,
                                                  SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricTerrainDepthOnlyPipeline(
    const device::GraphicsDevice& graphicsDevice, world::SurfaceDepthPassMode depthPassMode) {
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-volumetric-terrain-minimal",
                                                  volumetricTerrainDepthOnlyVertexSpecification, depthPassMode,
                                                  SDL_GPU_CULLMODE_BACK);
}

namespace detail {

struct OpaqueFluidDepthPipelineRegistry {
    std::mutex mutex;
    std::vector<std::pair<SDL_GPUGraphicsPipeline*, SDL_GPUGraphicsPipeline*>> entries;
};

[[nodiscard]] inline OpaqueFluidDepthPipelineRegistry& sharedOpaqueFluidDepthPipelineRegistry() noexcept {
    static OpaqueFluidDepthPipelineRegistry registry{};
    return registry;
}

inline void registerOpaqueFluidDepthPipeline(SDL_GPUGraphicsPipeline* cdlodDepthPipeline,
                                             SDL_GPUGraphicsPipeline* opaqueFluidDepthPipeline) {
    if (cdlodDepthPipeline == nullptr || opaqueFluidDepthPipeline == nullptr) {
        return;
    }
    auto& registry = sharedOpaqueFluidDepthPipelineRegistry();
    const std::scoped_lock lock(registry.mutex);
    for (auto& [key, value] : registry.entries) {
        if (key == cdlodDepthPipeline) {
            value = opaqueFluidDepthPipeline;
            return;
        }
    }
    registry.entries.emplace_back(cdlodDepthPipeline, opaqueFluidDepthPipeline);
}

inline void unregisterOpaqueFluidDepthPipeline(SDL_GPUGraphicsPipeline* cdlodDepthPipeline) noexcept {
    if (cdlodDepthPipeline == nullptr) {
        return;
    }
    auto& registry = sharedOpaqueFluidDepthPipelineRegistry();
    const std::scoped_lock lock(registry.mutex);
    std::erase_if(registry.entries, [cdlodDepthPipeline](const auto& entry) noexcept {
        return entry.first == cdlodDepthPipeline;
    });
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* lookupOpaqueFluidDepthPipeline(
    SDL_GPUGraphicsPipeline* cdlodDepthPipeline) noexcept {
    if (cdlodDepthPipeline == nullptr) {
        return nullptr;
    }
    auto& registry = sharedOpaqueFluidDepthPipelineRegistry();
    const std::scoped_lock lock(registry.mutex);
    for (const auto& [key, value] : registry.entries) {
        if (key == cdlodDepthPipeline) {
            return value;
        }
    }
    return nullptr;
}

} // namespace detail
} // namespace derivean::render::terrainTileManager
