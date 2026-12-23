#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <bit>
#include <cstring>
#include <glm/vec4.hpp>

namespace derivean::render::world {
namespace {

using engine::surfaceExplorer::cellsPerSurfaceChunkSide;
constexpr std::uint32_t surfaceIndicesCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t transitionVertexCount = surfaceIndicesCount + 4U * cellsPerSurfaceChunkSide * 3U;

[[nodiscard]] SurfaceGeometryDrawCounts computeDrawCounts(
    std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept {
    SurfaceGeometryDrawCounts counts{};
    std::uint32_t gapWordCount = 0U;
    std::uint32_t wallWordCount = 0U;
    std::uint32_t waterSurfaceWordCount = 0U;
    std::uint32_t waterVoxelRoofWordCount = 0U;
    std::uint32_t waterWallWordCount = 0U;
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        switch (entry->roofKind) {
        case SurfaceChunkRoofKind::Uniform:
            ++counts.uniformChunkCount;
            break;
        case SurfaceChunkRoofKind::Transition:
            ++counts.transitionChunkCount;
            break;
        case SurfaceChunkRoofKind::Mixed:
            ++counts.mixedChunkCount;
            break;
        case SurfaceChunkRoofKind::Heightfield:
            ++counts.heightfieldChunkCount;
            break;
        }
        gapWordCount += static_cast<std::uint32_t>(entry->gapWords.size());
        wallWordCount += static_cast<std::uint32_t>(entry->wallWords.size());
        waterSurfaceWordCount += static_cast<std::uint32_t>(entry->waterSurfaceWords.size());
        waterVoxelRoofWordCount += static_cast<std::uint32_t>(entry->waterVoxelRoofWords.size());
        waterWallWordCount += static_cast<std::uint32_t>(entry->waterWallWords.size());
    }
    counts.transitionRoofOffsetWords = counts.uniformChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.mixedRoofOffsetWords = counts.transitionRoofOffsetWords +
                                  counts.transitionChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.heightfieldRoofOffsetWords =
        counts.mixedRoofOffsetWords + counts.mixedChunkCount * static_cast<std::uint32_t>(mixedSurfaceChunkDrawWords);
    counts.gapOffsetWords = counts.heightfieldRoofOffsetWords +
                            counts.heightfieldChunkCount * static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords);
    counts.wallOffsetWords = counts.gapOffsetWords + gapWordCount;
    counts.waterSurfaceOffsetWords = counts.wallOffsetWords + wallWordCount;
    counts.waterVoxelRoofOffsetWords = counts.waterSurfaceOffsetWords + waterSurfaceWordCount;
    counts.waterWallOffsetWords = counts.waterVoxelRoofOffsetWords + waterVoxelRoofWordCount;
    counts.totalWordCount = counts.waterWallOffsetWords + waterWallWordCount;
    counts.gapCount = gapWordCount / static_cast<std::uint32_t>(surfaceGapDrawWords);
    counts.wallCount = wallWordCount / static_cast<std::uint32_t>(surfaceWallDrawWords);
    counts.waterSurfaceChunkCount = waterSurfaceWordCount / static_cast<std::uint32_t>(waterSurfaceChunkDrawWords);
    counts.waterVoxelRoofChunkCount =
        waterVoxelRoofWordCount / static_cast<std::uint32_t>(waterVoxelRoofChunkDrawWords);
    counts.waterWallCount = waterWallWordCount / static_cast<std::uint32_t>(waterWallDrawWords);
    return counts;
}

[[nodiscard]] bool ensureGpuBufferCapacity(SDL_GPUDevice* device, SurfaceGeometryGpuBuffer& buffer,
                                           std::uint32_t requiredBytes) {
    if (buffer.capacityBytes >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacity = std::bit_ceil(requiredBytes);
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, capacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    auto* transfer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (transfer == nullptr) {
        SDL_ReleaseGPUBuffer(device, storage);
        return false;
    }
    if (buffer.transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, buffer.transferBuffer);
    }
    if (buffer.storageBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer.storageBuffer);
    }
    buffer.storageBuffer = storage;
    buffer.transferBuffer = transfer;
    buffer.capacityBytes = capacity;
    return true;
}

} // namespace

void releaseSurfaceGeometryGpuBuffer(SDL_GPUDevice* device, SurfaceGeometryGpuBuffer& buffer) noexcept {
    if (device != nullptr) {
        if (buffer.transferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, buffer.transferBuffer);
        }
        if (buffer.storageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, buffer.storageBuffer);
        }
    }
    buffer = {};
}

bool uploadCachedSurfaceChunksToGpuBuffer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                          SurfaceGeometryGpuBuffer& buffer,
                                          std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                          std::size_t& uploadedBytesOut) {
    uploadedBytesOut = 0U;
    const SurfaceGeometryDrawCounts counts = computeDrawCounts(chunks);
    if (counts.totalWordCount == 0U) {
        buffer.drawCounts = counts;
        return true;
    }

    const std::uint32_t byteCount = counts.totalWordCount * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureGpuBufferCapacity(device, buffer, byteCount)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device, buffer.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    // Monotonic single-stream sequential writes avoid write-combining cache thrashing in mapped GPU staging memory.
    auto* writeCursor = static_cast<glm::vec4*>(mappedMemory);
    const auto copyUniformKind = [&](SurfaceChunkRoofKind roofKind, std::uint32_t expectedCount) noexcept {
        if (expectedCount == 0U) {
            return;
        }
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (entry->roofKind == roofKind) {
                writeCursor[0] = entry->uniformRoofWords[0];
                writeCursor[1] = entry->uniformRoofWords[1];
                writeCursor += surfaceChunkDrawWords;
            }
        }
    };
    const auto copyWordVectors = [&](std::uint32_t expectedCount, const auto& readWords) noexcept {
        if (expectedCount == 0U) {
            return;
        }
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            const std::vector<glm::vec4>& words = readWords(*entry);
            if (!words.empty()) {
                std::memcpy(writeCursor, words.data(), words.size() * sizeof(glm::vec4));
                writeCursor += words.size();
            }
        }
    };
    copyUniformKind(SurfaceChunkRoofKind::Uniform, counts.uniformChunkCount);
    copyUniformKind(SurfaceChunkRoofKind::Transition, counts.transitionChunkCount);
    copyWordVectors(counts.mixedChunkCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.mixedRoofWords;
    });
    copyWordVectors(counts.heightfieldChunkCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.heightfieldRoofWords;
    });
    copyWordVectors(counts.gapCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.gapWords;
    });
    copyWordVectors(counts.wallCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.wallWords;
    });
    copyWordVectors(counts.waterSurfaceChunkCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.waterSurfaceWords;
    });
    copyWordVectors(counts.waterVoxelRoofChunkCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.waterVoxelRoofWords;
    });
    copyWordVectors(counts.waterWallCount, [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
        return entry.waterWallWords;
    });

    SDL_UnmapGPUTransferBuffer(device, buffer.transferBuffer);
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{buffer.transferBuffer, 0U};
    const SDL_GPUBufferRegion destination{buffer.storageBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);
    buffer.drawCounts = counts;
    uploadedBytesOut = byteCount;
    return true;
}

void drawSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  PlanetSurfaceUniforms uniforms, const SurfaceGeometryGpuBuffer& buffer) {
    const SurfaceGeometryDrawCounts& counts = buffer.drawCounts;
    if (counts.totalWordCount == 0U || buffer.storageBuffer == nullptr) {
        return;
    }
    uniforms.regionalGeometry.w = counts.transitionRoofOffsetWords;
    uniforms.regionalGeometry.z = counts.mixedRoofOffsetWords;
    uniforms.heightfieldOffset = counts.heightfieldRoofOffsetWords;
    uniforms.gapOffset = counts.gapOffsetWords;
    uniforms.regionalGeometry.x = counts.wallOffsetWords;

    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &buffer.storageBuffer, 1U);
    const auto pushUniforms = [&] {
        SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    };
    // Draw near high-detail geometry before distant terrain so hardware early-Z rejects hidden horizon overdraw.
    if (counts.mixedChunkCount != 0U) {
        uniforms.surfaceGrid.w = 3U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.mixedChunkCount, 0U, 0U);
    }
    if (counts.wallCount != 0U) {
        uniforms.surfaceGrid.w = 2U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, 6U, counts.wallCount, 0U, 0U);
    }
    if (counts.gapCount != 0U) {
        uniforms.surfaceGrid.w = 1U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, 24U, counts.gapCount, 0U, 0U);
    }
    if (counts.transitionChunkCount != 0U) {
        uniforms.surfaceGrid.w = 4U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.transitionChunkCount, 0U, 0U);
    }
    if (counts.uniformChunkCount != 0U) {
        uniforms.surfaceGrid.w = 0U;
        pushUniforms();
        SDL_DrawGPUIndexedPrimitives(renderPass, surfaceIndicesCount, counts.uniformChunkCount, 0U, 0, 0U);
    }
    if (counts.heightfieldChunkCount != 0U) {
        uniforms.surfaceGrid.w = 5U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.heightfieldChunkCount, 0U, 0U);
    }
}

} // namespace derivean::render::world
