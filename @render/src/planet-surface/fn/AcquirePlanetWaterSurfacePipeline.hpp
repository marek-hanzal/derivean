#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/schema/WaterSurfaceDrawBatch.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <optional>
#include <span>

namespace derivean::render::world {

enum class PlanetWaterSurfacePipelineKind : std::uint8_t {
    Shoreline,
    Interior,
};

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetWaterSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice,
    SDL_GPUTextureFormat requestedColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID,
    PlanetWaterSurfacePipelineKind pipelineKind = PlanetWaterSurfacePipelineKind::Shoreline);

[[nodiscard]] SDL_GPUGraphicsPipeline* resolvePlanetWaterSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice, bool useLinearHdrPipeline, SDL_GPUTextureFormat resolvedColorFormat,
    SDL_GPUTextureFormat swapchainFormat, SDL_GPUGraphicsPipeline* hdrPipeline, SDL_GPUGraphicsPipeline* sdrPipeline,
    PlanetWaterSurfacePipelineKind pipelineKind) noexcept;

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireOpaqueDepthCopyPipeline(
    const device::GraphicsDevice& graphicsDevice,
    SDL_GPUTextureFormat colorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);

[[nodiscard]] std::uint32_t countActiveWaterSurfaceDrawItems(std::span<const WaterSurfaceDrawBatch> batches) noexcept;

void applyOptionalWaterPassViewport(SDL_GPURenderPass* renderPass, const std::optional<SDL_Rect>& viewport) noexcept;

} // namespace derivean::render::world
