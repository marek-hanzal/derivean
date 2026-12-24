#include "planet-surface/fn/SurfaceStaticGpuArenaOperations.hpp"

#include "planet-surface/fn/SurfaceStaticGpuArenaSlots.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaTransfer.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaTransient.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

using namespace detail;

[[nodiscard]] bool matchesLastUploadChunkRevisions(const SurfaceStaticGpuArenaState& arenaState,
                                                   std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept {
    if (!arenaState.hasLastUploadRecord || arenaState.lastUploadChunkRevisions.size() != chunks.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < chunks.size(); ++index) {
        if (chunks[index]->geometryRevision != arenaState.lastUploadChunkRevisions[index]) {
            return false;
        }
    }
    return true;
}

void recordLastUploadChunkRevisions(SurfaceStaticGpuArenaState& arenaState,
                                    std::span<const CachedSurfaceChunkGeometry* const> chunks, bool wasFullRebuild) {
    arenaState.lastUploadChunkRevisions.resize(chunks.size());
    for (std::size_t index = 0U; index < chunks.size(); ++index) {
        arenaState.lastUploadChunkRevisions[index] = chunks[index]->geometryRevision;
    }
    arenaState.lastUploadWasFullRebuild = wasFullRebuild;
    arenaState.hasLastUploadRecord = true;
}

} // namespace

bool canUploadSurfaceChunksViaPersistentArena(std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept {
    std::uint32_t unusedBucketIndex = 0U;
    std::uint32_t unusedBucketCapacityWords = 0U;
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (entry == nullptr || entry->geometryRevision == 0U) {
            return false;
        }
        if (!computeArenaWallBucket(static_cast<std::uint32_t>(entry->wallWords.size()), unusedBucketIndex,
                                    unusedBucketCapacityWords) ||
            !computeArenaWallBucket(static_cast<std::uint32_t>(entry->waterWallWords.size()), unusedBucketIndex,
                                    unusedBucketCapacityWords)) {
            return false;
        }
        if ((!entry->waterSurfaceWords.empty() && entry->waterSurfaceWords.size() != waterSurfaceChunkDrawWords) ||
            (!entry->waterVoxelRoofWords.empty() &&
             entry->waterVoxelRoofWords.size() != waterVoxelRoofChunkDrawWords)) {
            return false;
        }
    }
    return true;
}

bool uploadSurfaceChunksViaPersistentArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                           SurfaceGeometryGpuBuffer& buffer,
                                           std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                           std::size_t& uploadedBytesOut) {
    SurfaceStaticGpuArenaState& arenaState = buffer.arenaState;
    if (buffer.storageBuffer != nullptr && matchesLastUploadChunkRevisions(arenaState, chunks)) {
        std::uint32_t transientWordCount = 0U;
        const SurfaceGeometryDrawCounts counts =
            computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount);
        if (arenaState.lastUploadWasFullRebuild) {
            return stageAndUploadFullArenaSnapshot(device, commands, buffer, chunks, counts, uploadedBytesOut);
        }
        return stageAndUploadIncrementalArenaDelta(device, commands, buffer, chunks,
                                                   arenaState.lastUploadDirtyChunkIndices, counts, transientWordCount,
                                                   uploadedBytesOut);
    }

    const std::uint64_t nextSequence = arenaState.uploadSequence + 1U;
    std::uint32_t transientWordCount = 0U;
    static_cast<void>(computeArenaDrawCounts(chunks, 0U, transientWordCount));

    std::uint32_t totalArenaEligibleWords = 0U;
    std::uint32_t residentHitWords = 0U;
    std::vector<std::size_t> missingChunkIndices;
    missingChunkIndices.reserve(chunks.size());
    std::unordered_set<std::uint64_t> seenMissingRevisions;
    for (std::size_t index = 0U; index < chunks.size(); ++index) {
        const CachedSurfaceChunkGeometry& entry = *chunks[index];
        const std::uint32_t entryWords = chunkArenaPersistentWordCount(entry);
        if (entryWords == 0U) {
            continue;
        }
        totalArenaEligibleWords += entryWords;
        auto iterator = arenaState.residentSlots.find(entry.geometryRevision);
        if (iterator != arenaState.residentSlots.end()) {
            residentHitWords += entryWords;
            iterator->second.lastUsedUploadSequence = nextSequence;
        } else if (seenMissingRevisions.insert(entry.geometryRevision).second) {
            missingChunkIndices.push_back(index);
        }
    }

    constexpr std::uint32_t warmHorizonTargetArenaBytes = 64U * 1024U * 1024U;
    constexpr std::uint32_t maximumPersistentArenaBytes = 64U * 1024U * 1024U;
    constexpr std::size_t proactiveSlotReclamationThreshold = 12'288U;
    bool fullRebuildRequired = buffer.storageBuffer == nullptr || totalArenaEligibleWords == 0U ||
                               residentHitWords * 4U < totalArenaEligibleWords;
    std::uint32_t requestedGrowthCapacityBytes = 0U;
    if (!fullRebuildRequired) {
        if (arenaState.residentSlots.size() > proactiveSlotReclamationThreshold && !missingChunkIndices.empty()) {
            reclaimStaleArenaSlots(arenaState, nextSequence, arenaSlotReclamationGraceUploads);
        }
        const std::uint32_t capacityWords = buffer.capacityBytes / static_cast<std::uint32_t>(sizeof(glm::vec4));
        std::uint32_t extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
        if (arenaState.arenaHighWaterWords + extraBumpWords + transientWordCount > capacityWords) {
            reclaimStaleArenaSlots(arenaState, nextSequence, arenaSlotReclamationGraceUploads);
            extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
            if (arenaState.arenaHighWaterWords + extraBumpWords + transientWordCount > capacityWords &&
                buffer.capacityBytes >= warmHorizonTargetArenaBytes) {
                reclaimStaleArenaSlots(arenaState, nextSequence, emergencyArenaSlotReclamationGraceUploads);
                extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
            }
        }
        const std::uint32_t projectedWords = arenaState.arenaHighWaterWords + extraBumpWords + transientWordCount;
        if (projectedWords > capacityWords || projectedWords > maximumAddressableSurfaceArenaWords) {
            fullRebuildRequired = true;
            if (buffer.capacityBytes < maximumPersistentArenaBytes) {
                requestedGrowthCapacityBytes = std::min(maximumPersistentArenaBytes, buffer.capacityBytes * 2U);
            }
        }
    }

    arenaState.uploadSequence = nextSequence;
    if (fullRebuildRequired) {
        resetSurfaceStaticArenaState(arenaState);
        arenaState.residentSlots.reserve(chunks.size() * 2U);
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (chunkUsesPersistentArenaSlot(*entry) && !arenaState.residentSlots.contains(entry->geometryRevision)) {
                arenaState.residentSlots.emplace(entry->geometryRevision,
                                                 allocateArenaSlotForChunk(arenaState, *entry, nextSequence));
            }
        }
        const SurfaceGeometryDrawCounts counts =
            computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount);
        if (!stageAndUploadFullArenaSnapshot(device, commands, buffer, chunks, counts, uploadedBytesOut,
                                             requestedGrowthCapacityBytes)) {
            arenaState.hasLastUploadRecord = false;
            return false;
        }
        arenaState.lastUploadDirtyChunkIndices.clear();
        recordLastUploadChunkRevisions(arenaState, chunks, true);
        return true;
    }

    for (const std::size_t chunkIndex : missingChunkIndices) {
        const CachedSurfaceChunkGeometry& entry = *chunks[chunkIndex];
        arenaState.residentSlots.emplace(entry.geometryRevision,
                                         allocateArenaSlotForChunk(arenaState, entry, nextSequence));
    }
    const SurfaceGeometryDrawCounts counts =
        computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount);
    if (!stageAndUploadIncrementalArenaDelta(device, commands, buffer, chunks, missingChunkIndices, counts,
                                             transientWordCount, uploadedBytesOut)) {
        arenaState.hasLastUploadRecord = false;
        return false;
    }
    arenaState.lastUploadDirtyChunkIndices = std::move(missingChunkIndices);
    recordLastUploadChunkRevisions(arenaState, chunks, false);
    return true;
}

} // namespace derivean::render::world
