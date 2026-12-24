#include "planet-surface/fn/SurfaceStaticGpuArenaTransfer.hpp"

#include "planet-surface/fn/SurfaceGeometryStagingHelpers.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaSlots.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaTransient.hpp"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world::detail {
namespace {

void appendCoalescedCopyRegion(std::vector<SurfaceArenaCopyRegion>& copyRegions, std::uint32_t sourceByteOffset,
                               std::uint32_t destinationByteOffset, std::uint32_t byteCount) {
    if (byteCount == 0U) {
        return;
    }
    if (!copyRegions.empty()) {
        SurfaceArenaCopyRegion& previous = copyRegions.back();
        if (previous.sourceByteOffset + previous.byteCount == sourceByteOffset &&
            previous.destinationByteOffset + previous.byteCount == destinationByteOffset) {
            previous.byteCount += byteCount;
            return;
        }
    }
    copyRegions.push_back({sourceByteOffset, destinationByteOffset, byteCount});
}

void copySnapshotArenaBlock(glm::vec4* stagingBase, std::uint32_t baseWord, std::span<const glm::vec4> words,
                            std::uint32_t paddedWordCount = 0U) noexcept {
    if (words.empty()) {
        return;
    }
    const auto wordCount = static_cast<std::uint32_t>(words.size());
    std::memcpy(stagingBase + baseWord, words.data(), wordCount * sizeof(glm::vec4));
    if (paddedWordCount > wordCount) {
        std::memset(stagingBase + baseWord + wordCount, 0, (paddedWordCount - wordCount) * sizeof(glm::vec4));
    }
}

void stageDeltaArenaBlock(glm::vec4* stagingBase, std::uint32_t& stagingWordCursor,
                          std::vector<SurfaceArenaCopyRegion>& copyRegions, std::uint32_t baseWord,
                          std::span<const glm::vec4> words) {
    if (words.empty()) {
        return;
    }
    const auto wordCount = static_cast<std::uint32_t>(words.size());
    const std::uint32_t byteCount = wordCount * static_cast<std::uint32_t>(sizeof(glm::vec4));
    std::memcpy(stagingBase + stagingWordCursor, words.data(), byteCount);
    appendCoalescedCopyRegion(copyRegions, stagingWordCursor * static_cast<std::uint32_t>(sizeof(glm::vec4)),
                              baseWord * static_cast<std::uint32_t>(sizeof(glm::vec4)), byteCount);
    stagingWordCursor += wordCount;
}

} // namespace

bool stageAndUploadFullArenaSnapshot(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                     SurfaceGeometryGpuBuffer& buffer,
                                     std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                     const SurfaceGeometryDrawCounts& counts, std::size_t& uploadedBytesOut,
                                     std::uint32_t minimumStorageCapacityBytes) {
    if (counts.totalWordCount == 0U) {
        buffer.drawCounts = counts;
        uploadedBytesOut = 0U;
        return true;
    }
    if (counts.totalWordCount > maximumAddressableSurfaceArenaWords) {
        buffer.drawCounts = {};
        uploadedBytesOut = 0U;
        return false;
    }
    const std::uint32_t totalBytes = counts.totalWordCount * static_cast<std::uint32_t>(sizeof(glm::vec4));
    const std::uint32_t requestedStorageBytes = std::max(totalBytes, minimumStorageCapacityBytes);
    if (!ensureSurfaceStorageBufferCapacity(device, buffer, requestedStorageBytes, minimumStorageCapacityBytes == 0U) ||
        !ensureSurfaceTransferBufferCapacity(device, buffer, totalBytes)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, buffer.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* stagingBase = static_cast<glm::vec4*>(mappedMemory);
    const SurfaceStaticGpuArenaState& arenaState = buffer.arenaState;
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (!chunkUsesPersistentArenaSlot(*entry)) {
            continue;
        }
        const SurfaceArenaChunkSlot& slot = arenaState.residentSlots.at(entry->geometryRevision);
        if (slot.roofWordCount != 0U) {
            const auto& roofWords = entry->roofKind == SurfaceChunkRoofKind::Heightfield ? entry->heightfieldRoofWords
                                                                                         : entry->mixedRoofWords;
            copySnapshotArenaBlock(stagingBase, slot.roofBaseWord, roofWords);
        }
        if (slot.wallWordCount != 0U) {
            copySnapshotArenaBlock(stagingBase, slot.wallBaseWord, entry->wallWords, 4U << slot.wallBucketIndex);
        }
        if (slot.waterSurfaceWordCount != 0U) {
            copySnapshotArenaBlock(stagingBase, slot.waterSurfaceBaseWord, entry->waterSurfaceWords);
        }
        if (slot.waterVoxelRoofWordCount != 0U) {
            copySnapshotArenaBlock(stagingBase, slot.waterVoxelRoofBaseWord, entry->waterVoxelRoofWords);
        }
        if (slot.waterWallWordCount != 0U) {
            copySnapshotArenaBlock(stagingBase, slot.waterWallBaseWord, entry->waterWallWords,
                                   4U << slot.waterWallBucketIndex);
        }
    }
    writeArenaTransientPayload(stagingBase + arenaState.arenaHighWaterWords, chunks, arenaState, counts);
    SDL_UnmapGPUTransferBuffer(device, buffer.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{buffer.transferBuffer, 0U};
    const SDL_GPUBufferRegion destination{buffer.storageBuffer, 0U, totalBytes};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);

    buffer.drawCounts = counts;
    uploadedBytesOut = totalBytes;
    return true;
}

bool stageAndUploadIncrementalArenaDelta(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                         SurfaceGeometryGpuBuffer& buffer,
                                         std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                         std::span<const std::size_t> dirtyChunkIndices,
                                         const SurfaceGeometryDrawCounts& counts, std::uint32_t transientWordCount,
                                         std::size_t& uploadedBytesOut) {
    if (counts.totalWordCount > maximumAddressableSurfaceArenaWords) {
        buffer.drawCounts = {};
        uploadedBytesOut = 0U;
        return false;
    }
    const SurfaceStaticGpuArenaState& arenaState = buffer.arenaState;
    std::uint64_t dirtyWordCount = 0U;
    for (const std::size_t chunkIndex : dirtyChunkIndices) {
        const SurfaceArenaChunkSlot& slot = arenaState.residentSlots.at(chunks[chunkIndex]->geometryRevision);
        dirtyWordCount += static_cast<std::uint64_t>(slot.roofWordCount) + slot.wallWordCount +
                          slot.waterSurfaceWordCount + slot.waterVoxelRoofWordCount + slot.waterWallWordCount;
    }
    const std::uint64_t totalStagedWords = dirtyWordCount + transientWordCount;
    if (totalStagedWords == 0U) {
        buffer.drawCounts = counts;
        uploadedBytesOut = 0U;
        return true;
    }
    if (totalStagedWords > maximumAddressableSurfaceArenaWords) {
        buffer.drawCounts = {};
        uploadedBytesOut = 0U;
        return false;
    }
    const std::uint32_t totalStagedBytes =
        static_cast<std::uint32_t>(totalStagedWords) * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureSurfaceTransferBufferCapacity(device, buffer, totalStagedBytes)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, buffer.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* stagingBase = static_cast<glm::vec4*>(mappedMemory);
    std::uint32_t stagingWordCursor = 0U;
    std::vector<SurfaceArenaCopyRegion> copyRegions;
    copyRegions.reserve(dirtyChunkIndices.size() * 5U + 1U);
    for (const std::size_t chunkIndex : dirtyChunkIndices) {
        const CachedSurfaceChunkGeometry& entry = *chunks[chunkIndex];
        const SurfaceArenaChunkSlot& slot = arenaState.residentSlots.at(entry.geometryRevision);
        if (slot.roofWordCount != 0U) {
            const auto& roofWords =
                entry.roofKind == SurfaceChunkRoofKind::Heightfield ? entry.heightfieldRoofWords : entry.mixedRoofWords;
            stageDeltaArenaBlock(stagingBase, stagingWordCursor, copyRegions, slot.roofBaseWord, roofWords);
        }
        stageDeltaArenaBlock(stagingBase, stagingWordCursor, copyRegions, slot.wallBaseWord, entry.wallWords);
        stageDeltaArenaBlock(stagingBase, stagingWordCursor, copyRegions, slot.waterSurfaceBaseWord,
                             entry.waterSurfaceWords);
        stageDeltaArenaBlock(stagingBase, stagingWordCursor, copyRegions, slot.waterVoxelRoofBaseWord,
                             entry.waterVoxelRoofWords);
        stageDeltaArenaBlock(stagingBase, stagingWordCursor, copyRegions, slot.waterWallBaseWord, entry.waterWallWords);
    }
    if (transientWordCount != 0U) {
        writeArenaTransientPayload(stagingBase + stagingWordCursor, chunks, arenaState, counts);
        const std::uint32_t transientBytes = transientWordCount * static_cast<std::uint32_t>(sizeof(glm::vec4));
        appendCoalescedCopyRegion(copyRegions, stagingWordCursor * static_cast<std::uint32_t>(sizeof(glm::vec4)),
                                  arenaState.arenaHighWaterWords * static_cast<std::uint32_t>(sizeof(glm::vec4)),
                                  transientBytes);
        stagingWordCursor += transientWordCount;
    }
    SDL_UnmapGPUTransferBuffer(device, buffer.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    for (const SurfaceArenaCopyRegion& region : copyRegions) {
        const SDL_GPUTransferBufferLocation source{buffer.transferBuffer, region.sourceByteOffset};
        const SDL_GPUBufferRegion destination{buffer.storageBuffer, region.destinationByteOffset, region.byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    }
    SDL_EndGPUCopyPass(copyPass);

    buffer.drawCounts = counts;
    uploadedBytesOut = static_cast<std::size_t>(stagingWordCursor) * sizeof(glm::vec4);
    return true;
}

} // namespace derivean::render::world::detail
