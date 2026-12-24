#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"

#include "planet-surface/fn/SurfaceGeometryStagingHelpers.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaOperations.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstring>
#include <glm/vec4.hpp>

namespace derivean::render::world {
namespace {

using engine::surfaceExplorer::cellsPerSurfaceChunkSide;
constexpr std::uint32_t surfaceIndicesCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t transitionVertexCount = surfaceIndicesCount + 4U * cellsPerSurfaceChunkSide * 3U;
constexpr std::uint32_t arenaIndirectionPassFlag = 0x10U;

[[nodiscard]] SurfaceGeometryDrawCounts computeDirectDrawCounts(
    std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept {
    SurfaceGeometryDrawCounts counts{};
    const SurfaceGeometryWordTotals totals = tallySurfaceGeometryChunkRecords(chunks, counts);
    counts.uniformRoofOffsetWords = 0U;
    counts.transitionRoofOffsetWords = counts.uniformChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.mixedRoofOffsetWords = counts.transitionRoofOffsetWords +
                                  counts.transitionChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.regularHeightfieldOffsetWords =
        counts.mixedRoofOffsetWords + counts.mixedChunkCount * static_cast<std::uint32_t>(mixedSurfaceChunkDrawWords);
    counts.heightfieldRoofOffsetWords = counts.regularHeightfieldOffsetWords;
    counts.transitionHeightfieldOffsetWords =
        counts.regularHeightfieldOffsetWords +
        counts.regularHeightfieldChunkCount * static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords);
    counts.gapOffsetWords =
        counts.transitionHeightfieldOffsetWords +
        counts.transitionHeightfieldChunkCount * static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords);
    counts.wallOffsetWords = counts.gapOffsetWords + totals.gapWordCount;
    counts.interiorWaterSurfaceOffsetWords = counts.wallOffsetWords + totals.wallWordCount;
    counts.waterSurfaceOffsetWords = counts.interiorWaterSurfaceOffsetWords;
    counts.shorelineWaterSurfaceOffsetWords =
        counts.interiorWaterSurfaceOffsetWords +
        counts.interiorWaterSurfaceChunkCount * static_cast<std::uint32_t>(waterSurfaceChunkDrawWords);
    counts.waterVoxelRoofOffsetWords = counts.interiorWaterSurfaceOffsetWords + totals.waterSurfaceWordCount;
    counts.waterWallOffsetWords = counts.waterVoxelRoofOffsetWords + totals.waterVoxelRoofWordCount;
    counts.totalWordCount = counts.waterWallOffsetWords + totals.waterWallWordCount;
    counts.usesArenaIndirection = false;
    return counts;
}

[[nodiscard]] bool uploadCachedSurfaceChunksDirectly(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                     SurfaceGeometryGpuBuffer& buffer,
                                                     std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                     std::size_t& uploadedBytesOut) {
    buffer.arenaState = {};
    buffer.arenaState.requiresFullRebuild = true;
    buffer.arenaState.hasPendingDirectUpload = true;
    const SurfaceGeometryDrawCounts counts = computeDirectDrawCounts(chunks);
    if (counts.totalWordCount == 0U) {
        buffer.drawCounts = counts;
        return true;
    }
    const auto failDirectUpload = [&]() noexcept {
        buffer.drawCounts = {};
        buffer.arenaState.hasPendingDirectUpload = false;
        uploadedBytesOut = 0U;
        return false;
    };

    const std::uint32_t byteCount = counts.totalWordCount * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureSurfaceStorageBufferCapacity(device, buffer, byteCount, false) ||
        !ensureSurfaceTransferBufferCapacity(device, buffer, byteCount)) {
        return failDirectUpload();
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device, buffer.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return failDirectUpload();
    }
    auto* writeCursor = static_cast<glm::vec4*>(mappedMemory);
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Uniform, counts.uniformChunkCount);
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Transition, counts.transitionChunkCount);
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.mixedChunkCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.mixedRoofWords;
                                });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.regularHeightfieldChunkCount,
        [](const CachedSurfaceChunkGeometry& entry) noexcept {
            return isRegularIndexedHeightfieldChunk(entry);
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.heightfieldRoofWords;
        });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.transitionHeightfieldChunkCount,
        [](const CachedSurfaceChunkGeometry& entry) noexcept {
            return !entry.omitOpaqueRoofPass && entry.roofKind == SurfaceChunkRoofKind::Heightfield &&
                   !isRegularIndexedHeightfieldChunk(entry);
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.heightfieldRoofWords;
        });
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.gapCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.gapWords;
                                });
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.wallCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.wallWords;
                                });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.interiorWaterSurfaceChunkCount,
        [](const CachedSurfaceChunkGeometry& entry) noexcept {
            return !entry.waterSurfaceWords.empty() && !entry.waterSurfaceHasDryShorelineVertex;
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.waterSurfaceWords;
        });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.shorelineWaterSurfaceChunkCount,
        [](const CachedSurfaceChunkGeometry& entry) noexcept {
            return !entry.waterSurfaceWords.empty() && entry.waterSurfaceHasDryShorelineVertex;
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.waterSurfaceWords;
        });
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.waterVoxelRoofChunkCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.waterVoxelRoofWords;
                                });
    copySurfaceChunkWordVectors(writeCursor, chunks, counts.waterWallCount,
                                [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
                                    return entry.waterWallWords;
                                });

    SDL_UnmapGPUTransferBuffer(device, buffer.transferBuffer);
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return failDirectUpload();
    }
    const SDL_GPUTransferBufferLocation source{buffer.transferBuffer, 0U};
    const SDL_GPUBufferRegion destination{buffer.storageBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);
    buffer.drawCounts = counts;
    uploadedBytesOut = byteCount;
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
    if (chunks.empty()) {
        buffer.drawCounts = {};
        buffer.arenaState.hasLastUploadRecord = false;
        buffer.arenaState.lastUploadChunkRevisions.clear();
        buffer.arenaState.lastUploadDirtyChunkIndices.clear();
        buffer.arenaState.lastUploadWasFullRebuild = false;
        return true;
    }
    if (canUploadSurfaceChunksViaPersistentArena(chunks)) {
        return uploadSurfaceChunksViaPersistentArena(device, commands, buffer, chunks, uploadedBytesOut);
    }
    return uploadCachedSurfaceChunksDirectly(device, commands, buffer, chunks, uploadedBytesOut);
}

void finishSurfaceGeometryGpuBufferSubmission(SurfaceGeometryGpuBuffer& buffer, bool wasSubmitted) noexcept {
    finishSurfaceStaticArenaSubmission(buffer.arenaState, wasSubmitted);
}

void drawSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  PlanetSurfaceUniforms uniforms, const SurfaceGeometryGpuBuffer& buffer) {
    const SurfaceGeometryDrawCounts& counts = buffer.drawCounts;
    if (counts.totalWordCount == 0U || buffer.storageBuffer == nullptr) {
        return;
    }
    const std::uint32_t indirectionFlag = counts.usesArenaIndirection ? arenaIndirectionPassFlag : 0U;
    uniforms.regionalGeometry.z = counts.mixedRoofOffsetWords;
    uniforms.gapOffset = counts.gapOffsetWords;
    uniforms.regionalGeometry.x = counts.wallOffsetWords;

    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &buffer.storageBuffer, 1U);
    const auto pushUniforms = [&] {
        SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    };
    // Draw near high-detail geometry before distant terrain so hardware early-Z rejects hidden horizon overdraw.
    if (counts.mixedChunkCount != 0U) {
        uniforms.surfaceGrid.w = 3U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.mixedChunkCount, 0U, 0U);
    }
    if (counts.wallCount != 0U) {
        uniforms.surfaceGrid.w = 2U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, 6U, counts.wallCount, 0U, 0U);
    }
    if (counts.gapCount != 0U) {
        uniforms.surfaceGrid.w = 1U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, 24U, counts.gapCount, 0U, 0U);
    }
    if (counts.transitionChunkCount != 0U) {
        uniforms.regionalGeometry.w = counts.transitionRoofOffsetWords;
        uniforms.surfaceGrid.w = 4U;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.transitionChunkCount, 0U, 0U);
    }
    if (counts.uniformChunkCount != 0U) {
        uniforms.regionalGeometry.w = counts.uniformRoofOffsetWords;
        uniforms.surfaceGrid.w = 0U;
        pushUniforms();
        SDL_DrawGPUIndexedPrimitives(renderPass, surfaceIndicesCount, counts.uniformChunkCount, 0U, 0, 0U);
    }
    if (counts.regularHeightfieldChunkCount != 0U) {
        uniforms.heightfieldOffset = counts.regularHeightfieldOffsetWords;
        uniforms.surfaceGrid.w = 6U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUIndexedPrimitives(renderPass, surfaceIndicesCount, counts.regularHeightfieldChunkCount, 0U, 0, 0U);
    }
    if (counts.transitionHeightfieldChunkCount != 0U) {
        uniforms.heightfieldOffset = counts.transitionHeightfieldOffsetWords;
        uniforms.surfaceGrid.w = 5U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionVertexCount, counts.transitionHeightfieldChunkCount, 0U, 0U);
    }
}

} // namespace derivean::render::world
