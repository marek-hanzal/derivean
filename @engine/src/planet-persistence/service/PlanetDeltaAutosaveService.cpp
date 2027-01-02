// Cohesive live dirty-chunk autosave coordinator (274 lines): tracks dirty chunk generations, compresses only newly
// modified chunks + edits + player session via cached `ZSTD_CDict`, and commits `.drvdelta` atomically.
#include "planet-persistence/service/PlanetDeltaAutosaveService.hpp"

#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaCodec.hpp"
#include "planet-persistence/fn/SurfaceDeltaZstdDictionary.hpp"

#include <chrono>
#include <cstring>
#include <utility>

namespace derivean::engine::planetPersistence {
namespace {

[[nodiscard]] DirtyChunkDeltaFrame buildCompactedDeltaFrame(
    const std::array<std::uint8_t, 32>& planetIdentityHash, std::uint64_t baseCheckpointStep,
    std::uint64_t baseSnapshotRevision, std::uint64_t generation,
    const std::map<SurfaceChunkKey, DirtySurfaceChunkDelta>& chunkDeltas,
    const std::vector<SurfaceEditDeltaRecord>& surfaceEditDeltas,
    const std::optional<PlayerSessionState>& latestPlayerSession) {
    DirtyChunkDeltaFrame frame{
        .planetIdentityHash = planetIdentityHash,
        .baseCheckpointStep = baseCheckpointStep,
        .baseSnapshotRevision = baseSnapshotRevision,
        .deltaGeneration = generation,
        .appendedSurfaceEditDeltas = surfaceEditDeltas,
        .playerSession = latestPlayerSession,
    };
    frame.dirtyChunks.reserve(chunkDeltas.size());
    for (const auto& [chunkKey, chunkDelta] : chunkDeltas) {
        static_cast<void>(chunkKey);
        frame.dirtyChunks.push_back(chunkDelta);
    }
    return frame;
}

} // namespace

PlanetDeltaAutosaveService::PlanetDeltaAutosaveService(int compressionLevel,
                                                       std::shared_ptr<const ZstdDictionaryCodec> compressionDictionary)
    : compressionLevel_(compressionLevel),
      compressionDictionary_(compressionDictionary ? std::move(compressionDictionary)
                                                   : acquireSharedSurfaceDeltaZstdDictionary()) {
}

void PlanetDeltaAutosaveService::bindToArchiveCheckpoint(const std::array<std::uint8_t, 32>& planetIdentityHash,
                                                         std::uint64_t baseCheckpointStep,
                                                         std::uint64_t baseSnapshotRevision,
                                                         const CoalescedDirtyChunkDeltaState* preloadedDeltaState) {
    planetIdentityHash_ = planetIdentityHash;
    baseCheckpointStep_ = baseCheckpointStep;
    baseSnapshotRevision_ = baseSnapshotRevision;
    dirtyChunkGeneration_ = 0U;
    lastSavedGeneration_ = 0U;
    chunkDeltas_.clear();
    dirtyChunkKeys_.clear();
    surfaceEditDeltas_.clear();
    lastSavedEditCount_ = 0U;
    latestPlayerSession_.reset();
    playerSessionDirty_ = false;
    cachedCompressedRecords_.clear();
    cachedRecordCount_ = 0U;

    if (preloadedDeltaState != nullptr && preloadedDeltaState->planetIdentityHash == planetIdentityHash &&
        preloadedDeltaState->baseCheckpointStep == baseCheckpointStep &&
        preloadedDeltaState->baseSnapshotRevision == baseSnapshotRevision) {
        chunkDeltas_ = preloadedDeltaState->chunkDeltas;
        surfaceEditDeltas_ = preloadedDeltaState->surfaceEditDeltas;
        latestPlayerSession_ = preloadedDeltaState->latestPlayerSession;
        dirtyChunkGeneration_ = preloadedDeltaState->latestGeneration;
        lastSavedGeneration_ = preloadedDeltaState->latestGeneration;
        lastSavedEditCount_ = surfaceEditDeltas_.size();
        if (!chunkDeltas_.empty() || !surfaceEditDeltas_.empty() || latestPlayerSession_.has_value()) {
            const DirtyChunkDeltaFrame baselineFrame =
                buildCompactedDeltaFrame(planetIdentityHash_, baseCheckpointStep_, baseSnapshotRevision_,
                                         lastSavedGeneration_, chunkDeltas_, surfaceEditDeltas_, latestPlayerSession_);
            if (auto encoded =
                    encodeDeltaAutosaveRecordPacket(baselineFrame, compressionLevel_, compressionDictionary_.get());
                encoded) {
                cachedCompressedRecords_ = std::move(encoded->serializedRecordBytes);
                cachedRecordCount_ = 1U;
            }
        }
    }
}

void PlanetDeltaAutosaveService::recordDirtyChunkDelta(DirtySurfaceChunkDelta chunkDelta) {
    ++dirtyChunkGeneration_;
    chunkDelta.dirtyGeneration = dirtyChunkGeneration_;
    const SurfaceChunkKey chunkKey = chunkDelta.chunkKey;
    chunkDeltas_.insert_or_assign(chunkKey, std::move(chunkDelta));
    dirtyChunkKeys_.insert(chunkKey);
}

void PlanetDeltaAutosaveService::appendSurfaceEditDelta(const SurfaceEditDeltaRecord& editDelta) {
    ++dirtyChunkGeneration_;
    surfaceEditDeltas_.push_back(editDelta);
}

void PlanetDeltaAutosaveService::updatePlayerSession(PlayerSessionState sessionState) {
    ++dirtyChunkGeneration_;
    latestPlayerSession_ = std::move(sessionState);
    playerSessionDirty_ = true;
}

bool PlanetDeltaAutosaveService::hasPendingDirtyChanges() const noexcept {
    return !dirtyChunkKeys_.empty() || surfaceEditDeltas_.size() > lastSavedEditCount_ || playerSessionDirty_;
}

CoalescedDirtyChunkDeltaState PlanetDeltaAutosaveService::snapshotCoalescedState() const {
    return CoalescedDirtyChunkDeltaState{
        .planetIdentityHash = planetIdentityHash_,
        .baseCheckpointStep = baseCheckpointStep_,
        .baseSnapshotRevision = baseSnapshotRevision_,
        .latestGeneration = dirtyChunkGeneration_,
        .replayedRecordCount = cachedRecordCount_,
        .chunkDeltas = chunkDeltas_,
        .surfaceEditDeltas = surfaceEditDeltas_,
        .latestPlayerSession = latestPlayerSession_,
    };
}

std::expected<void, std::string> PlanetDeltaAutosaveService::writeSidecarFileLocked(
    const std::filesystem::path& deltaPath, FileDurabilityMode durabilityMode,
    std::uint64_t& totalSidecarBytesOut) const {
    const DeltaAutosaveFileHeader fileHeader{
        .formatMagic = deltaAutosaveFormatMagic,
        .formatVersion = deltaAutosaveFormatVersion,
        .headerFlags = 0U,
        .planetIdentityHash = planetIdentityHash_,
        .baseCheckpointStep = baseCheckpointStep_,
        .baseSnapshotRevision = baseSnapshotRevision_,
        .latestGeneration = dirtyChunkGeneration_,
        .recordCount = cachedRecordCount_,
        .dictionaryIdentifier = compressionDictionary_ ? compressionDictionary_->dictionaryIdentifier() : 0U,
        .dictionaryChecksum = compressionDictionary_ ? compressionDictionary_->dictionaryChecksum() : 0U,
    };
    const auto encodedHeader = encodeDeltaAutosaveFileHeader(fileHeader);
    const std::size_t totalByteCount = encodedHeader.size() + cachedCompressedRecords_.size();
    if (totalByteCount > maximumDeltaAutosaveFileByteSize) {
        return std::unexpected("Delta autosave sidecar exceeds maximum supported file byte size");
    }

    std::vector<std::uint8_t> combined(totalByteCount);
    std::memcpy(combined.data(), encodedHeader.data(), encodedHeader.size());
    if (!cachedCompressedRecords_.empty()) {
        cacheHints::copyNonTemporalBytes(combined.data() + encodedHeader.size(), cachedCompressedRecords_.data(),
                                         cachedCompressedRecords_.size());
    }
    totalSidecarBytesOut = static_cast<std::uint64_t>(totalByteCount);
    return writeFileAtomically(deltaPath, combined, durabilityMode);
}

std::expected<DirtyChunkDeltaAutosaveReport, std::string> PlanetDeltaAutosaveService::flushDirtyDeltaAutosave(
    const std::filesystem::path& deltaPath, FileDurabilityMode durabilityMode) {
    const auto startClock = std::chrono::steady_clock::now();
    if (!hasPendingDirtyChanges()) {
        return DirtyChunkDeltaAutosaveReport{
            .deltaFilePath = deltaPath,
            .savedGeneration = lastSavedGeneration_,
            .totalRecordCount = cachedRecordCount_,
            .elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count(),
            .usedSurfaceDictionary = compressionDictionary_ != nullptr,
            .wroteDeltaToDisk = false,
        };
    }
    if (cachedRecordCount_ >= maximumDeltaAutosaveRecordCount) {
        return compactDeltaAutosave(deltaPath, durabilityMode);
    }

    DirtyChunkDeltaFrame incrementalFrame{
        .planetIdentityHash = planetIdentityHash_,
        .baseCheckpointStep = baseCheckpointStep_,
        .baseSnapshotRevision = baseSnapshotRevision_,
        .deltaGeneration = dirtyChunkGeneration_,
    };
    incrementalFrame.dirtyChunks.reserve(dirtyChunkKeys_.size());
    for (const SurfaceChunkKey& chunkKey : dirtyChunkKeys_) {
        if (const auto iterator = chunkDeltas_.find(chunkKey); iterator != chunkDeltas_.end()) {
            incrementalFrame.dirtyChunks.push_back(iterator->second);
        }
    }
    if (surfaceEditDeltas_.size() > lastSavedEditCount_) {
        incrementalFrame.appendedSurfaceEditDeltas.assign(
            surfaceEditDeltas_.begin() + static_cast<std::ptrdiff_t>(lastSavedEditCount_), surfaceEditDeltas_.end());
    }
    if (playerSessionDirty_ && latestPlayerSession_.has_value()) {
        incrementalFrame.playerSession = latestPlayerSession_;
    }

    auto encodedRecord =
        encodeDeltaAutosaveRecordPacket(incrementalFrame, compressionLevel_, compressionDictionary_.get());
    if (!encodedRecord) {
        return std::unexpected(std::move(encodedRecord.error()));
    }
    const std::size_t previousRecordBufferSize = cachedCompressedRecords_.size();
    cachedCompressedRecords_.insert(cachedCompressedRecords_.end(), encodedRecord->serializedRecordBytes.begin(),
                                    encodedRecord->serializedRecordBytes.end());
    ++cachedRecordCount_;

    std::uint64_t totalSidecarBytes = 0U;
    if (auto written = writeSidecarFileLocked(deltaPath, durabilityMode, totalSidecarBytes); !written) {
        cachedCompressedRecords_.resize(previousRecordBufferSize);
        --cachedRecordCount_;
        return std::unexpected(std::move(written.error()));
    }

    dirtyChunkKeys_.clear();
    lastSavedEditCount_ = surfaceEditDeltas_.size();
    playerSessionDirty_ = false;
    lastSavedGeneration_ = dirtyChunkGeneration_;
    return DirtyChunkDeltaAutosaveReport{
        .deltaFilePath = deltaPath,
        .savedGeneration = lastSavedGeneration_,
        .dirtyChunkCount = incrementalFrame.dirtyChunks.size(),
        .appendedEditDeltaCount = incrementalFrame.appendedSurfaceEditDeltas.size(),
        .totalRecordCount = cachedRecordCount_,
        .uncompressedFrameBytes = encodedRecord->header.uncompressedPayloadSizeBytes,
        .compressedFrameBytes = encodedRecord->header.compressedPayloadSizeBytes,
        .totalSidecarFileBytes = totalSidecarBytes,
        .elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count(),
        .usedSurfaceDictionary = encodedRecord->usedSurfaceDictionary,
        .wroteDeltaToDisk = true,
    };
}

std::expected<DirtyChunkDeltaAutosaveReport, std::string> PlanetDeltaAutosaveService::compactDeltaAutosave(
    const std::filesystem::path& deltaPath, FileDurabilityMode durabilityMode) {
    const auto startClock = std::chrono::steady_clock::now();
    const DirtyChunkDeltaFrame compactedFrame =
        buildCompactedDeltaFrame(planetIdentityHash_, baseCheckpointStep_, baseSnapshotRevision_, dirtyChunkGeneration_,
                                 chunkDeltas_, surfaceEditDeltas_, latestPlayerSession_);
    auto encodedRecord =
        encodeDeltaAutosaveRecordPacket(compactedFrame, compressionLevel_, compressionDictionary_.get());
    if (!encodedRecord) {
        return std::unexpected(std::move(encodedRecord.error()));
    }

    std::vector<std::uint8_t> previousRecords = std::move(cachedCompressedRecords_);
    const std::uint32_t previousCount = cachedRecordCount_;
    cachedCompressedRecords_ = std::move(encodedRecord->serializedRecordBytes);
    cachedRecordCount_ = 1U;

    std::uint64_t totalSidecarBytes = 0U;
    if (auto written = writeSidecarFileLocked(deltaPath, durabilityMode, totalSidecarBytes); !written) {
        cachedCompressedRecords_ = std::move(previousRecords);
        cachedRecordCount_ = previousCount;
        return std::unexpected(std::move(written.error()));
    }

    dirtyChunkKeys_.clear();
    lastSavedEditCount_ = surfaceEditDeltas_.size();
    playerSessionDirty_ = false;
    lastSavedGeneration_ = dirtyChunkGeneration_;
    return DirtyChunkDeltaAutosaveReport{
        .deltaFilePath = deltaPath,
        .savedGeneration = lastSavedGeneration_,
        .dirtyChunkCount = compactedFrame.dirtyChunks.size(),
        .appendedEditDeltaCount = compactedFrame.appendedSurfaceEditDeltas.size(),
        .totalRecordCount = cachedRecordCount_,
        .uncompressedFrameBytes = encodedRecord->header.uncompressedPayloadSizeBytes,
        .compressedFrameBytes = encodedRecord->header.compressedPayloadSizeBytes,
        .totalSidecarFileBytes = totalSidecarBytes,
        .elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count(),
        .usedSurfaceDictionary = encodedRecord->usedSurfaceDictionary,
        .wroteDeltaToDisk = true,
    };
}

} // namespace derivean::engine::planetPersistence
