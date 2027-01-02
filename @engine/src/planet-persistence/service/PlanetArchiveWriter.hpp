#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/schema/CapturedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"
#include "planet-persistence/schema/PlanetArchiveHeader.hpp"
#include "planet-persistence/schema/PlanetArchiveSummary.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <cstdio>
#include <expected>
#include <filesystem>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// Streaming RAII `.drvplanet` archive writer that compresses and flushes checkpoints directly to a sibling
// temporary file with O(1) memory overhead, then commits the finalized header + index + footer atomically.
class PlanetArchiveWriter final {
  public:
    PlanetArchiveWriter() noexcept = default;
    ~PlanetArchiveWriter() noexcept;

    PlanetArchiveWriter(const PlanetArchiveWriter&) = delete;
    PlanetArchiveWriter& operator=(const PlanetArchiveWriter&) = delete;

    [[nodiscard]] std::expected<void, std::string> open(
        const std::filesystem::path& outputArchivePath, const planetRun::Configuration& configuration,
        std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears,
        int compressionLevel = defaultArchiveCompressionLevel);

    [[nodiscard]] std::expected<PlanetArchiveCheckpointEntry, std::string> appendSnapshot(
        const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue = nullptr);

    [[nodiscard]] std::expected<PlanetArchiveCheckpointEntry, std::string> appendCapturedCheckpoint(
        const CapturedPlanetCheckpoint& capturedCheckpoint);

    [[nodiscard]] std::expected<PlanetArchiveSummary, std::string> finalize();

    void abort() noexcept;

    [[nodiscard]] bool isOpen() const noexcept {
        return fileHandle_ != nullptr;
    }

  private:
    std::FILE* fileHandle_ = nullptr;
    std::filesystem::path destinationPath_{};
    std::filesystem::path temporaryPath_{};
    PlanetArchiveHeader header_{};
    int compressionLevel_ = defaultArchiveCompressionLevel;
    std::uint64_t currentOffsetBytes_ = 0U;
    std::vector<PlanetArchiveCheckpointEntry> checkpoints_{};
};

} // namespace derivean::engine::planetPersistence
