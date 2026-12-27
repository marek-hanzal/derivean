#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"

#include "planet-surface/fn/BuildSurfaceIndexGrid.hpp"
#include "planet-surface/fn/SurfaceGeometryStagingHelpers.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaOperations.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstring>
#include <glm/vec4.hpp>

namespace derivean::render::world {
namespace {

using engine::surfaceExplorer::cellsPerSurfaceChunkSide;
constexpr std::uint32_t surfaceIndicesCount = surfaceGridIndicesCount;
constexpr std::uint32_t transitionVertexCount = surfaceIndicesCount + 4U * cellsPerSurfaceChunkSide * 3U;
constexpr std::uint32_t transitionHeightfieldWithSkirtVertexCount = transitionVertexCount + surfaceSkirtIndicesCount;
constexpr std::uint32_t arenaIndirectionPassFlag = 0x10U;

[[nodiscard]] SurfaceGeometryDrawCounts computeDirectDrawCounts(
    std::span<const CachedSurfaceChunkGeometry* const> chunks,
    std::span<const std::uint8_t> suppressOpaqueRoofMask) noexcept {
    SurfaceGeometryDrawCounts counts{};
    const SurfaceGeometryWordTotals totals = tallySurfaceGeometryChunkRecords(chunks, counts, suppressOpaqueRoofMask);
    counts.uniformRoofOffsetWords = 0U;
    counts.transitionRoofOffsetWords = counts.uniformChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.regularHeightfieldOffsetWords =
        counts.transitionRoofOffsetWords +
        counts.transitionChunkCount * static_cast<std::uint32_t>(surfaceChunkDrawWords);
    counts.heightfieldRoofOffsetWords = counts.regularHeightfieldOffsetWords;
    counts.transitionHeightfieldOffsetWords =
        counts.regularHeightfieldOffsetWords +
        counts.regularHeightfieldChunkCount * static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords);
    counts.gapOffsetWords =
        counts.transitionHeightfieldOffsetWords +
        counts.transitionHeightfieldChunkCount * static_cast<std::uint32_t>(heightfieldSurfaceChunkDrawWords);
    counts.interiorWaterSurfaceOffsetWords = counts.gapOffsetWords + totals.gapWordCount;
    counts.waterSurfaceOffsetWords = counts.interiorWaterSurfaceOffsetWords;
    counts.shorelineWaterSurfaceOffsetWords =
        counts.interiorWaterSurfaceOffsetWords +
        counts.interiorWaterSurfaceChunkCount * static_cast<std::uint32_t>(waterSurfaceChunkDrawWords);
    counts.totalWordCount = counts.interiorWaterSurfaceOffsetWords + totals.waterSurfaceWordCount;
    counts.usesArenaIndirection = false;
    return counts;
}

[[nodiscard]] bool uploadCachedSurfaceChunksDirectly(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                     SurfaceGeometryGpuBuffer& buffer,
                                                     std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                     std::size_t& uploadedBytesOut,
                                                     std::span<const std::uint8_t> suppressOpaqueRoofMask) {
    buffer.arenaState = {};
    buffer.arenaState.requiresFullRebuild = true;
    buffer.arenaState.hasPendingDirectUpload = true;
    const SurfaceGeometryDrawCounts counts = computeDirectDrawCounts(chunks, suppressOpaqueRoofMask);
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
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Uniform, counts.uniformChunkCount,
                                suppressOpaqueRoofMask);
    copyUniformRoofChunksByKind(writeCursor, chunks, SurfaceChunkRoofKind::Transition, counts.transitionChunkCount,
                                suppressOpaqueRoofMask);
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.regularHeightfieldChunkCount,
        [&](const CachedSurfaceChunkGeometry& entry, std::size_t chunkIndex) noexcept {
            return isRegularIndexedHeightfieldChunk(entry, chunkIndex, suppressOpaqueRoofMask);
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.heightfieldRoofWords;
        });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.transitionHeightfieldChunkCount,
        [&](const CachedSurfaceChunkGeometry& entry, std::size_t chunkIndex) noexcept {
            return !isSurfaceChunkOpaqueRoofOmitted(entry, chunkIndex, suppressOpaqueRoofMask) &&
                   entry.roofKind == SurfaceChunkRoofKind::Heightfield &&
                   !isRegularIndexedHeightfieldChunk(entry, chunkIndex, suppressOpaqueRoofMask);
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.heightfieldRoofWords;
        });
    copySurfaceChunkWordVectors(
        writeCursor, chunks, counts.gapCount,
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.gapWords;
        },
        suppressOpaqueRoofMask);
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.interiorWaterSurfaceChunkCount,
        [](const CachedSurfaceChunkGeometry& entry, std::size_t) noexcept {
            return !entry.waterSurfaceWords.empty() && !entry.waterSurfaceHasDryShorelineVertex;
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.waterSurfaceWords;
        });
    copyFilteredSurfaceChunkWordVectors(
        writeCursor, chunks, counts.shorelineWaterSurfaceChunkCount,
        [](const CachedSurfaceChunkGeometry& entry, std::size_t) noexcept {
            return !entry.waterSurfaceWords.empty() && entry.waterSurfaceHasDryShorelineVertex;
        },
        [](const CachedSurfaceChunkGeometry& entry) -> const auto& {
            return entry.waterSurfaceWords;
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
                                          std::size_t& uploadedBytesOut,
                                          std::span<const std::uint8_t> suppressOpaqueRoofMask) {
    uploadedBytesOut = 0U;
    if (chunks.empty()) {
        buffer.drawCounts = {};
        buffer.arenaState.hasLastUploadRecord = false;
        buffer.arenaState.lastUploadChunkSignatures.clear();
        buffer.arenaState.lastUploadDirtyChunkIndices.clear();
        buffer.arenaState.lastUploadWasFullRebuild = false;
        return true;
    }
    if (canUploadSurfaceChunksViaPersistentArena(chunks)) {
        return uploadSurfaceChunksViaPersistentArena(device, commands, buffer, chunks, uploadedBytesOut,
                                                     suppressOpaqueRoofMask);
    }
    return uploadCachedSurfaceChunksDirectly(device, commands, buffer, chunks, uploadedBytesOut,
                                             suppressOpaqueRoofMask);
}

void finishSurfaceGeometryGpuBufferSubmission(SurfaceGeometryGpuBuffer& buffer, bool wasSubmitted) noexcept {
    finishSurfaceStaticArenaSubmission(buffer.arenaState, wasSubmitted);
}

void drawSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  PlanetSurfaceUniforms uniforms, const SurfaceGeometryGpuBuffer& buffer,
                                  bool pushFragmentUniforms) {
    const SurfaceGeometryDrawCounts& counts = buffer.drawCounts;
    if (counts.totalWordCount == 0U || buffer.storageBuffer == nullptr) {
        return;
    }
    const std::uint32_t indirectionFlag = counts.usesArenaIndirection ? arenaIndirectionPassFlag : 0U;
    uniforms.regionalGeometry.x = counts.gapOffsetWords;

    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &buffer.storageBuffer, 1U);
    const auto pushUniforms = [&] {
        SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        if (pushFragmentUniforms) {
            SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        }
    };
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
        uniforms.regionalGeometry.z = counts.regularHeightfieldOffsetWords;
        uniforms.surfaceGrid.w = 6U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUIndexedPrimitives(renderPass, surfaceHeightfieldWithSkirtIndicesCount,
                                     counts.regularHeightfieldChunkCount, 0U, 0, 0U);
    }
    if (counts.transitionHeightfieldChunkCount != 0U) {
        uniforms.regionalGeometry.z = counts.transitionHeightfieldOffsetWords;
        uniforms.surfaceGrid.w = 5U | indirectionFlag;
        pushUniforms();
        SDL_DrawGPUPrimitives(renderPass, transitionHeightfieldWithSkirtVertexCount,
                              counts.transitionHeightfieldChunkCount, 0U, 0U);
    }
}

} // namespace derivean::render::world
