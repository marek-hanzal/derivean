#pragma once

#include "camera/type/DiagnosticRenderMode.hpp"
#include "camera/type/ViewMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// RAII hardware renderer for authoritative 3D voxel surfaces and the 3D orbital planet globe.
class WorldRenderer {
public:
    WorldRenderer() = default;
    ~WorldRenderer();

    WorldRenderer(const WorldRenderer&) = delete;
    WorldRenderer& operator=(const WorldRenderer&) = delete;

    bool initialize(const device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;

    bool uploadSurfaceMesh(
        SDL_GPUCommandBuffer* commandBuffer,
        const engine::voxel::SurfaceMeshData& meshData
    );

    void drawSurfaceMesh(
        SDL_GPUCommandBuffer* commandBuffer,
        SDL_GPUTexture* colorTargetTexture,
        SDL_GPUTexture* depthTargetTexture,
        const glm::mat4& viewProjectionMatrix,
        engine::camera::ViewMode activeViewMode,
        engine::camera::DiagnosticRenderMode activeRenderMode,
        float elevationHalfRangeMeters,
        float flowSpeedScaleMetersPerSecond,
        const glm::vec3& shadingDirectionUnit
    ) const;

private:
    bool ensureBufferCapacities(std::uint32_t requiredVertexBytes, std::uint32_t requiredIndexBytes);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* surfacePipeline_ = nullptr;
    SDL_GPUBuffer* vertexBuffer_ = nullptr;
    SDL_GPUBuffer* indexBuffer_ = nullptr;
    SDL_GPUTransferBuffer* stagingBuffer_ = nullptr;

    std::uint32_t vertexBufferCapacityBytes_ = 0;
    std::uint32_t indexBufferCapacityBytes_ = 0;
    std::uint32_t stagingBufferCapacityBytes_ = 0;
    std::uint32_t uploadedIndexCount_ = 0;
};

} // namespace derivean::render::world
