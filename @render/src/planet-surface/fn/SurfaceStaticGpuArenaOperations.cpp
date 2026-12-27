#include "planet-surface/fn/SurfaceStaticGpuArenaOperations.hpp"

#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaSlots.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaTransfer.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaTransient.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

using namespace detail;

[[nodiscard]] bool matchesLastUploadChunkSignatures(const SurfaceStaticGpuArenaState& arenaState,
                                                    std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                    std::span<const std::uint8_t> suppressOpaqueRoofMask) noexcept {
    return arenaState.hasLastUploadRecord &&
           cachedSurfaceEntrySignaturesMatch(chunks, arenaState.lastUploadChunkSignatures, suppressOpaqueRoofMask);
}

void clearLastArenaUploadRecord(SurfaceStaticGpuArenaState& arenaState) noexcept {
    arenaState.hasLastUploadRecord = false;
    arenaState.lastUploadChunkSignatures.clear();
    arenaState.lastUploadDirtyChunkIndices.clear();
    arenaState.lastUploadWasFullRebuild = false;
}

void recordLastUploadChunkSignatures(SurfaceStaticGpuArenaState& arenaState,
                                     std::span<const CachedSurfaceChunkGeometry* const> chunks, bool wasFullRebuild,
                                     std::span<const std::uint8_t> suppressOpaqueRoofMask) {
    captureCachedSurfaceEntrySignatures(chunks, arenaState.lastUploadChunkSignatures, suppressOpaqueRoofMask);
    arenaState.lastUploadWasFullRebuild = wasFullRebuild;
    arenaState.hasLastUploadRecord = true;
}

} // namespace

void finishSurfaceStaticArenaSubmission(SurfaceStaticGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        arenaState.hasPendingArenaMutation = false;
        if (!arenaState.hasPendingDirectUpload) {
            arenaState.requiresFullRebuild = false;
        }
        arenaState.hasPendingDirectUpload = false;
        clearLastArenaUploadRecord(arenaState);
        return;
    }
    if (arenaState.hasPendingArenaMutation) {
        resetSurfaceStaticArenaState(arenaState);
        arenaState.requiresFullRebuild = true;
    } else if (arenaState.hasPendingDirectUpload) {
        arenaState.requiresFullRebuild = true;
    }
    arenaState.hasPendingArenaMutation = false;
    arenaState.hasPendingDirectUpload = false;
    clearLastArenaUploadRecord(arenaState);
}

bool canUploadSurfaceChunksViaPersistentArena(std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept {
    for (const CachedSurfaceChunkGeometry* entry : chunks) {
        if (entry == nullptr || entry->geometryRevision == 0U) {
            return false;
        }
        if (!entry->omitOpaqueRoofPass && entry->roofKind == SurfaceChunkRoofKind::Heightfield &&
            entry->heightfieldRoofWords.size() != heightfieldSurfaceChunkDrawWords) {
            return false;
        }
        if (!entry->waterSurfaceWords.empty() && entry->waterSurfaceWords.size() != waterSurfaceChunkDrawWords) {
            return false;
        }
    }
    return true;
}

bool uploadSurfaceChunksViaPersistentArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                           SurfaceGeometryGpuBuffer& buffer,
                                           std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                           std::size_t& uploadedBytesOut,
                                           std::span<const std::uint8_t> suppressOpaqueRoofMask) {
    SurfaceStaticGpuArenaState& arenaState = buffer.arenaState;
    const auto failAndRequireFullRebuild = [&]() noexcept {
        resetSurfaceStaticArenaState(arenaState);
        arenaState.requiresFullRebuild = true;
        arenaState.hasPendingArenaMutation = false;
        arenaState.hasPendingDirectUpload = false;
        clearLastArenaUploadRecord(arenaState);
        buffer.drawCounts = {};
        uploadedBytesOut = 0U;
        return false;
    };

    if (buffer.storageBuffer != nullptr && !arenaState.requiresFullRebuild &&
        matchesLastUploadChunkSignatures(arenaState, chunks, suppressOpaqueRoofMask)) {
        std::uint32_t transientWordCount = 0U;
        const SurfaceGeometryDrawCounts counts =
            computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount, suppressOpaqueRoofMask);
        const bool uploaded = arenaState.lastUploadWasFullRebuild
                                  ? stageAndUploadFullArenaSnapshot(device, commands, buffer, chunks, counts,
                                                                    uploadedBytesOut, 0U, suppressOpaqueRoofMask)
                                  : stageAndUploadIncrementalArenaDelta(
                                        device, commands, buffer, chunks, arenaState.lastUploadDirtyChunkIndices,
                                        counts, transientWordCount, uploadedBytesOut, suppressOpaqueRoofMask);
        if (!uploaded) {
            return failAndRequireFullRebuild();
        }
        if (arenaState.lastUploadWasFullRebuild || !arenaState.lastUploadDirtyChunkIndices.empty()) {
            arenaState.hasPendingArenaMutation = true;
        }
        arenaState.hasPendingDirectUpload = false;
        return true;
    }

    const std::uint64_t nextSequence = arenaState.uploadSequence + 1U;
    std::uint32_t transientWordCount = 0U;
    static_cast<void>(computeArenaDrawCounts(chunks, 0U, transientWordCount, suppressOpaqueRoofMask));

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
    bool fullRebuildRequired = buffer.storageBuffer == nullptr || arenaState.requiresFullRebuild ||
                               arenaState.hasPendingArenaMutation || totalArenaEligibleWords == 0U ||
                               residentHitWords * 4U < totalArenaEligibleWords;
    bool reclaimedAnySlot = false;
    std::uint32_t requestedGrowthCapacityBytes = 0U;
    if (!fullRebuildRequired) {
        if (arenaState.residentSlots.size() > proactiveSlotReclamationThreshold && !missingChunkIndices.empty()) {
            reclaimedAnySlot =
                reclaimStaleArenaSlots(arenaState, nextSequence, arenaSlotReclamationGraceUploads) || reclaimedAnySlot;
        }
        const std::uint32_t capacityWords = buffer.capacityBytes / static_cast<std::uint32_t>(sizeof(glm::vec4));
        std::uint32_t extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
        const auto exceedsArenaCapacity = [&](std::uint32_t bumpWords) noexcept {
            const std::uint64_t projected =
                static_cast<std::uint64_t>(arenaState.arenaHighWaterWords) + bumpWords + transientWordCount;
            return projected > capacityWords || projected > maximumAddressableSurfaceArenaWords;
        };
        if (exceedsArenaCapacity(extraBumpWords)) {
            reclaimedAnySlot =
                reclaimStaleArenaSlots(arenaState, nextSequence, arenaSlotReclamationGraceUploads) || reclaimedAnySlot;
            extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
            if (exceedsArenaCapacity(extraBumpWords) && buffer.capacityBytes >= warmHorizonTargetArenaBytes) {
                const bool emergencyReclaimed =
                    reclaimStaleArenaSlots(arenaState, nextSequence, emergencyArenaSlotReclamationGraceUploads);
                if (emergencyReclaimed) {
                    ++arenaState.emergencyReclamationCount;
                }
                reclaimedAnySlot = emergencyReclaimed || reclaimedAnySlot;
                extraBumpWords = estimateExtraBumpWordsForMissingChunks(arenaState, chunks, missingChunkIndices);
            }
        }
        if (exceedsArenaCapacity(extraBumpWords)) {
            fullRebuildRequired = true;
            if (buffer.capacityBytes < maximumPersistentArenaBytes) {
                requestedGrowthCapacityBytes = std::min(maximumPersistentArenaBytes, buffer.capacityBytes * 2U);
            }
        }
    }

    arenaState.uploadSequence = nextSequence;
    if (fullRebuildRequired) {
        ++arenaState.totalFullRebuildCount;
        resetSurfaceStaticArenaState(arenaState);
        arenaState.residentSlots.reserve(chunks.size() * 2U);
        for (const CachedSurfaceChunkGeometry* entry : chunks) {
            if (chunkUsesPersistentArenaSlot(*entry) && !arenaState.residentSlots.contains(entry->geometryRevision)) {
                arenaState.residentSlots.emplace(entry->geometryRevision,
                                                 allocateArenaSlotForChunk(arenaState, *entry, nextSequence));
                ++arenaState.totalAllocatedSlotCount;
            }
        }
        const SurfaceGeometryDrawCounts counts =
            computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount, suppressOpaqueRoofMask);
        if (!stageAndUploadFullArenaSnapshot(device, commands, buffer, chunks, counts, uploadedBytesOut,
                                             requestedGrowthCapacityBytes, suppressOpaqueRoofMask)) {
            return failAndRequireFullRebuild();
        }
        arenaState.hasPendingArenaMutation = true;
        arenaState.hasPendingDirectUpload = false;
        arenaState.lastUploadDirtyChunkIndices.clear();
        recordLastUploadChunkSignatures(arenaState, chunks, true, suppressOpaqueRoofMask);
        return true;
    }

    for (const std::size_t chunkIndex : missingChunkIndices) {
        const CachedSurfaceChunkGeometry& entry = *chunks[chunkIndex];
        arenaState.residentSlots.emplace(entry.geometryRevision,
                                         allocateArenaSlotForChunk(arenaState, entry, nextSequence));
        ++arenaState.totalAllocatedSlotCount;
    }
    const SurfaceGeometryDrawCounts counts =
        computeArenaDrawCounts(chunks, arenaState.arenaHighWaterWords, transientWordCount, suppressOpaqueRoofMask);
    if (!stageAndUploadIncrementalArenaDelta(device, commands, buffer, chunks, missingChunkIndices, counts,
                                             transientWordCount, uploadedBytesOut, suppressOpaqueRoofMask)) {
        return failAndRequireFullRebuild();
    }
    if (!missingChunkIndices.empty() || reclaimedAnySlot) {
        arenaState.hasPendingArenaMutation = true;
    }
    arenaState.hasPendingDirectUpload = false;
    arenaState.lastUploadDirtyChunkIndices = std::move(missingChunkIndices);
    recordLastUploadChunkSignatures(arenaState, chunks, false, suppressOpaqueRoofMask);
    return true;
}

} // namespace derivean::render::world
