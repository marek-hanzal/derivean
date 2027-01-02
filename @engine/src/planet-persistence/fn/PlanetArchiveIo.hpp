#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/schema/CapturedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/LoadedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/PlanetArchiveSummary.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// Validates a named save slot identifier (`^[a-z0-9_-]{1,32}$`).
[[nodiscard]] std::expected<void, std::string> validatePlanetStorageSlotName(std::string_view slotName);

// Determines whether a Deep Time transition from previousStep -> currentStep crossed a periodic
// checkpointIntervalMegayears boundary or reached the final completed state (step == stepCount).
[[nodiscard]] bool shouldCaptureDeepTimeCheckpoint(std::uint64_t previousStep, std::uint64_t currentStep,
                                                   std::uint64_t stepCount,
                                                   std::uint64_t checkpointIntervalMegayears) noexcept;

// Serializes and zstd-compresses a single committed snapshot into a standalone checkpoint packet.
[[nodiscard]] std::expected<CapturedPlanetCheckpoint, std::string> captureCompressedPlanetCheckpoint(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot,
    int compressionLevel = defaultArchiveCompressionLevel, core::WorkQueue* workQueue = nullptr);

// Reads only the header, footer, and checkpoint index table in O(1) I/O without reading compressed payloads.
[[nodiscard]] std::expected<PlanetArchiveSummary, std::string> inspectPlanetArchive(
    const std::filesystem::path& archivePath);

// Reads the raw zstd-compressed payload bytes of an existing checkpoint entry in O(1) random seek.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> readRawCompressedCheckpointPayload(
    const std::filesystem::path& archivePath, const PlanetArchiveCheckpointEntry& entry,
    core::WorkQueue* workQueue = nullptr);

// Performs an O(1) random seek to the requested checkpoint step (or final checkpoint if unspecified), verifies
// its checksum, decompresses via zstd, reconstructs the shared VoronoiSphereGrid, and validates physical state.
[[nodiscard]] std::expected<LoadedPlanetCheckpoint, std::string> loadPlanetCheckpoint(
    const std::filesystem::path& archivePath, std::optional<std::uint64_t> requestedStep = std::nullopt,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::planetPersistence
