#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/schema/CapturedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/PlanetArchiveSummary.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

struct RecordedRunCheckpointMetadata {
    std::uint64_t runIdentity = 0U;
    std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears;
    std::optional<std::filesystem::path> sourceArchivePath{};
    std::array<std::uint8_t, 32> sourcePlanetIdentityHash{};
    std::uint64_t loadedCheckpointStep = 0U;
    std::uint64_t loadedSnapshotRevision = 0U;
};

struct RecordedRunCheckpoints {
    std::uint64_t runIdentity = 0U;
    std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears;
    std::optional<std::filesystem::path> sourceArchivePath{};
    std::array<std::uint8_t, 32> sourcePlanetIdentityHash{};
    std::uint64_t loadedCheckpointStep = 0U;
    std::uint64_t loadedSnapshotRevision = 0U;
    std::shared_ptr<const ZstdDictionaryCodec> archiveDictionary{};
    std::vector<CapturedPlanetCheckpoint> capturedCheckpoints{};
};

// Thread-safe per-run Deep-Time checkpoint recorder owned by PlanetControl and fed by RunController.
// Captures compressed periodic checkpoints (default every 250 Myr) plus the final completed state (4.568 Gyr)
// on the background worker thread without stalling frame rendering.
class DeepTimeCheckpointRecorder final {
  public:
    explicit DeepTimeCheckpointRecorder(std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears,
                                        int compressionLevel = defaultArchiveCompressionLevel) noexcept;

    void resetForFreshRun(std::uint64_t runIdentity,
                          std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears);
    void ensureFreshRunInitialized(std::uint64_t runIdentity,
                                   std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears);

    void resetForLoadedArchive(std::uint64_t runIdentity, const std::filesystem::path& sourceArchivePath,
                               const PlanetArchiveHeader& archiveHeader,
                               const PlanetArchiveCheckpointEntry& loadedEntry);

    void onSnapshotCommitted(std::uint64_t runIdentity, const planetRun::Configuration& configuration,
                             const std::shared_ptr<const planetRun::Snapshot>& previousSnapshot,
                             const std::shared_ptr<const planetRun::Snapshot>& committedSnapshot,
                             core::WorkQueue* workQueue = nullptr);

    [[nodiscard]] RecordedRunCheckpointMetadata snapshotMetadata() const;
    [[nodiscard]] RecordedRunCheckpoints snapshotRecordedState() const;

    // Writes all recorded checkpoints plus the current committed snapshot into one immutable `.drvplanet` archive.
    // Deduplicates checkpoints by (step, revision) and copies pre-loaded checkpoints without recompression.
    [[nodiscard]] std::expected<PlanetArchiveSummary, std::string> writeArchiveWithCurrentSnapshot(
        const std::filesystem::path& destinationArchivePath, const planetRun::Configuration& configuration,
        const planetRun::Snapshot& currentSnapshot, core::WorkQueue* workQueue = nullptr) const;

  private:
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex mutex_{};
    std::uint64_t runIdentity_ = 0U;
    std::uint64_t checkpointIntervalMegayears_ = defaultCheckpointIntervalMegayears;
    int compressionLevel_ = defaultArchiveCompressionLevel;
    std::optional<std::filesystem::path> sourceArchivePath_{};
    std::array<std::uint8_t, 32> sourcePlanetIdentityHash_{};
    std::uint64_t loadedCheckpointStep_ = 0U;
    std::uint64_t loadedSnapshotRevision_ = 0U;
    mutable std::shared_ptr<const ZstdDictionaryCodec> archiveDictionary_{};
    mutable bool archiveDictionaryTrainingAttempted_ = false;
    std::vector<CapturedPlanetCheckpoint> capturedCheckpoints_{};
};

} // namespace derivean::engine::planetPersistence
