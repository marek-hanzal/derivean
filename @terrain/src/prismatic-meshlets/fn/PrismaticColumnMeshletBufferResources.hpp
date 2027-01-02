#pragma once

#include "prismatic-meshlets/constant/PrismaticColumnMeshletConstants.hpp"
#include "prismatic-meshlets/fn/BuildStaticPrismaticColumnIndexTable.hpp"
#include "prismatic-meshlets/schema/PrismaticColumnInstanceRecord.hpp"
#include "prismatic-meshlets/schema/PrismaticColumnMeshletVertex.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::terrain::prismaticMeshlets {

struct PrismaticColumnMeshletBufferResources {
    SDL_GPUBuffer* staticIndexBuffer = nullptr;
    SDL_GPUBuffer* verticesBuffer = nullptr;
    SDL_GPUBuffer* instancesBuffer = nullptr;
    SDL_GPUBuffer* indirectCommandBuffer = nullptr;
    SDL_GPUTransferBuffer* staticIndexTransferBuffer = nullptr;
    SDL_GPUTransferBuffer* indirectResetTransferBuffer = nullptr;
    std::uint32_t capacityColumnCount = 0U;
    std::size_t allocatedGpuBytes = 0U;
};

inline void releasePrismaticColumnBufferResources(SDL_GPUDevice* device,
                                                  PrismaticColumnMeshletBufferResources& resources) noexcept {
    if (device != nullptr) {
        if (resources.staticIndexTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, resources.staticIndexTransferBuffer);
        }
        if (resources.indirectResetTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, resources.indirectResetTransferBuffer);
        }
        for (SDL_GPUBuffer* buffer : {resources.staticIndexBuffer, resources.verticesBuffer, resources.instancesBuffer,
                                      resources.indirectCommandBuffer}) {
            if (buffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, buffer);
            }
        }
    }
    resources = {};
}

[[nodiscard]] inline bool createPrismaticColumnBufferResources(
    SDL_GPUDevice* device, std::uint32_t capacityColumnCount,
    PrismaticColumnMeshletBufferResources& resourcesOut) noexcept {
    if (device == nullptr || capacityColumnCount == 0U) {
        return false;
    }
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo description{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &description);
    };

    constexpr std::uint32_t indexBytes =
        prismaticColumnTotalIndexCount * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const std::uint32_t verticesBytes = capacityColumnCount * prismaticColumnTotalVertexCount *
                                        static_cast<std::uint32_t>(sizeof(PrismaticColumnMeshletVertex));
    const std::uint32_t instancesBytes =
        capacityColumnCount * static_cast<std::uint32_t>(sizeof(PrismaticColumnInstanceRecord));
    constexpr std::uint32_t indirectBytes = prismaticColumnIndirectBufferBytes;

    resourcesOut.staticIndexBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indexBytes);
    resourcesOut.verticesBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                     verticesBytes);
    resourcesOut.instancesBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                     instancesBytes);
    resourcesOut.indirectCommandBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes);

    const SDL_GPUTransferBufferCreateInfo indexTransferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, indexBytes, 0U};
    resourcesOut.staticIndexTransferBuffer = SDL_CreateGPUTransferBuffer(device, &indexTransferDescription);

    const SDL_GPUTransferBufferCreateInfo resetTransferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, indirectBytes,
                                                                   0U};
    resourcesOut.indirectResetTransferBuffer = SDL_CreateGPUTransferBuffer(device, &resetTransferDescription);

    const bool allAllocated =
        resourcesOut.staticIndexBuffer != nullptr && resourcesOut.verticesBuffer != nullptr &&
        resourcesOut.instancesBuffer != nullptr && resourcesOut.indirectCommandBuffer != nullptr &&
        resourcesOut.staticIndexTransferBuffer != nullptr && resourcesOut.indirectResetTransferBuffer != nullptr;
    if (!allAllocated) {
        releasePrismaticColumnBufferResources(device, resourcesOut);
        return false;
    }

    resourcesOut.capacityColumnCount = capacityColumnCount;
    resourcesOut.allocatedGpuBytes =
        static_cast<std::size_t>(indexBytes) + verticesBytes + instancesBytes + indirectBytes;
    return true;
}

[[nodiscard]] inline bool uploadBytesToPrismaticColumnBuffer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                             SDL_GPUTransferBuffer* transferBuffer,
                                                             SDL_GPUBuffer* destinationBuffer, const void* sourceBytes,
                                                             std::uint32_t byteCount, bool cycleDestination) noexcept {
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, sourceBytes, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{destinationBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, cycleDestination);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

[[nodiscard]] inline bool uploadStaticPrismaticColumnIndexTable(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    const PrismaticColumnMeshletBufferResources& resources) noexcept {
    constexpr auto byteCount =
        static_cast<std::uint32_t>(staticPrismaticColumnIndexTable.size() * sizeof(std::uint16_t));
    return uploadBytesToPrismaticColumnBuffer(device, commandBuffer, resources.staticIndexTransferBuffer,
                                              resources.staticIndexBuffer, staticPrismaticColumnIndexTable.data(),
                                              byteCount, false);
}

[[nodiscard]] inline bool resetPrismaticColumnIndirectDrawCommand(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    const PrismaticColumnMeshletBufferResources& resources) noexcept {
    const std::array<std::uint32_t, prismaticColumnIndirectBufferWordCount> resetWords{
        prismaticColumnTotalIndexCount, 0U, 0U, 0U, 0U, 0U,
    };
    return uploadBytesToPrismaticColumnBuffer(device, commandBuffer, resources.indirectResetTransferBuffer,
                                              resources.indirectCommandBuffer, resetWords.data(),
                                              prismaticColumnIndirectBufferBytes, true);
}

} // namespace derivean::terrain::prismaticMeshlets
