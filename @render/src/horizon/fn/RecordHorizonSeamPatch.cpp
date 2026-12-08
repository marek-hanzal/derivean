#include "horizon/fn/RecordHorizonSeamPatch.hpp"

#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"

#include <array>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::render::horizon {

std::optional<std::uint32_t> recordHorizonSeamPatch(
    HorizonSeamPatchCache& cache,
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUCopyPass* copyPass,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* transferBuffer,
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept {
    if (planetGrid.totalCellCount == 0U) {
        return 0U;
    }
    const glm::vec3 anchorUp{
        static_cast<float>(anchor.upAxis.coordinateX),
        static_cast<float>(anchor.upAxis.coordinateY),
        static_cast<float>(anchor.upAxis.coordinateZ),
    };
    const glm::vec3 anchorEast{
        static_cast<float>(anchor.eastAxis.coordinateX),
        static_cast<float>(anchor.eastAxis.coordinateY),
        static_cast<float>(anchor.eastAxis.coordinateZ),
    };
    const bool uploadIsVisible = cache.recordingCommandBuffer == nullptr || cache.recordingCommandBuffer == commandBuffer;
    if (uploadIsVisible && cache.triangleCount != 0U && cache.planetCellCount == planetGrid.totalCellCount &&
        glm::length(anchorUp - cache.anchorUp) <= 1.0e-7f && glm::length(anchorEast - cache.anchorEast) <= 1.0e-7f) {
        return cache.triangleCount;
    }

    std::array<engine::gpu::GpuHorizonSeamTriangle, engine::gpu::kMaxHorizonSeamTriangles> triangles{};
    const std::uint32_t triangleCount = engine::gpu::buildHorizonSeamPatchTriangles(planetGrid, anchor, triangles);
    if (triangleCount == 0U) {
        return 0U;
    }
    const auto byteCount = triangleCount * static_cast<std::uint32_t>(sizeof(triangles.front()));
    if (copyPass == nullptr) {
        if (!simulation::uploadBufferWithinCommandBuffer(
                gpuDevice, commandBuffer, destinationBuffer, transferBuffer, triangles.data(), byteCount
            )) {
            return std::nullopt;
        }
    } else {
        void* mapped = SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true);
        if (mapped == nullptr) {
            return std::nullopt;
        }
        std::memcpy(mapped, triangles.data(), byteCount);
        SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
        const SDL_GPUTransferBufferLocation source{transferBuffer, 0U};
        const SDL_GPUBufferRegion destination{destinationBuffer, 0U, byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    }
    cache = {commandBuffer, triangleCount, planetGrid.totalCellCount, anchorUp, anchorEast};
    return triangleCount;
}

void resolveHorizonSeamPatchSubmission(
    HorizonSeamPatchCache& cache,
    SDL_GPUCommandBuffer* commandBuffer,
    bool submitted
) noexcept {
    if (commandBuffer == nullptr || cache.recordingCommandBuffer != commandBuffer) {
        return;
    }
    if (submitted) {
        cache.recordingCommandBuffer = nullptr;
    } else {
        cache = {};
    }
}

} // namespace derivean::render::horizon
