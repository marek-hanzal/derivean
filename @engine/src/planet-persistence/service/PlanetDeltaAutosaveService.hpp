#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/schema/DirtyChunkDeltaAutosaveTypes.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

// Stateful live dirty-chunk tracker and incremental `< 2 ms` delta autosave coordinator.
// Serializes and compresses strictly the chunks modified since `lastSavedGeneration` using a cached
// domain-trained `ZSTD_CDict`, writing an atomic CRC-32 protected `.drvdelta` sidecar (`write temp -> rename`).
class PlanetDeltaAutosaveService final {
  public:
    explicit PlanetDeltaAutosaveService(int compressionLevel = defaultArchiveCompressionLevel,
                                        std::shared_ptr<const ZstdDictionaryCodec> compressionDictionary = nullptr);

    void bindToArchiveCheckpoint(const std::array<std::uint8_t, 32>& planetIdentityHash,
                                 std::uint64_t baseCheckpointStep, std::uint64_t baseSnapshotRevision,
                                 const CoalescedDirtyChunkDeltaState* preloadedDeltaState = nullptr);

    void recordDirtyChunkDelta(DirtySurfaceChunkDelta chunkDelta);
    void appendSurfaceEditDelta(const SurfaceEditDeltaRecord& editDelta);
    void updatePlayerSession(PlayerSessionState sessionState);

    [[nodiscard]] bool hasPendingDirtyChanges() const noexcept;

    [[nodiscard]] std::size_t dirtyChunkCount() const noexcept {
        return dirtyChunkKeys_.size();
    }

    [[nodiscard]] std::size_t totalTrackedChunkCount() const noexcept {
        return chunkDeltas_.size();
    }

    [[nodiscard]] std::uint64_t dirtyChunkGeneration() const noexcept {
        return dirtyChunkGeneration_;
    }

    [[nodiscard]] std::uint64_t lastSavedGeneration() const noexcept {
        return lastSavedGeneration_;
    }

    [[nodiscard]] CoalescedDirtyChunkDeltaState snapshotCoalescedState() const;

    // Compresses ONLY dirty chunks + newly appended edit deltas + dirty session delta since `lastSavedGeneration`
    // and commits the updated `.drvdelta` sidecar atomically (`write temp -> rename`).
    [[nodiscard]] std::expected<DirtyChunkDeltaAutosaveReport, std::string> flushDirtyDeltaAutosave(
        const std::filesystem::path& deltaPath,
        FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered);

    // Coalesces all tracked chunk deltas, edit deltas, and latest player session into a single compact `.drvdelta`.
    [[nodiscard]] std::expected<DirtyChunkDeltaAutosaveReport, std::string> compactDeltaAutosave(
        const std::filesystem::path& deltaPath,
        FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered);

  private:
    [[nodiscard]] std::expected<void, std::string> writeSidecarFileLocked(const std::filesystem::path& deltaPath,
                                                                          FileDurabilityMode durabilityMode,
                                                                          std::uint64_t& totalSidecarBytesOut) const;

    int compressionLevel_ = defaultArchiveCompressionLevel;
    std::shared_ptr<const ZstdDictionaryCodec> compressionDictionary_{};
    std::array<std::uint8_t, 32> planetIdentityHash_{};
    std::uint64_t baseCheckpointStep_ = 0U;
    std::uint64_t baseSnapshotRevision_ = 0U;
    std::uint64_t dirtyChunkGeneration_ = 0U;
    std::uint64_t lastSavedGeneration_ = 0U;

    std::map<SurfaceChunkKey, DirtySurfaceChunkDelta> chunkDeltas_{};
    std::set<SurfaceChunkKey> dirtyChunkKeys_{};
    std::vector<SurfaceEditDeltaRecord> surfaceEditDeltas_{};
    std::size_t lastSavedEditCount_ = 0U;
    std::optional<PlayerSessionState> latestPlayerSession_{};
    bool playerSessionDirty_ = false;

    std::vector<std::uint8_t> cachedCompressedRecords_{};
    std::uint32_t cachedRecordCount_ = 0U;
};

} // namespace derivean::engine::planetPersistence
