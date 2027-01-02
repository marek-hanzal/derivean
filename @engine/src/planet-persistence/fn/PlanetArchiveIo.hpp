#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/schema/CapturedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/LoadedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/PlanetArchiveSummary.hpp"
#include "planet-persistence/service/MappedReadOnlyFile.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <expected>
#include <filesystem>
#include <memory>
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

// Serializes and zstd-compresses a single committed snapshot into a standalone checkpoint packet,
// optionally reusing a compiled archive `ZstdDictionaryCodec`.
[[nodiscard]] std::expected<CapturedPlanetCheckpoint, std::string> captureCompressedPlanetCheckpoint(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot,
    int compressionLevel = defaultArchiveCompressionLevel, core::WorkQueue* workQueue = nullptr,
    const ZstdDictionaryCodec* compressionDictionary = nullptr);

// Validates header, footer, optional embedded dictionary CRC, and checkpoint index zero-copy from a mapped archive.
[[nodiscard]] std::expected<PlanetArchiveSummary, std::string> inspectMappedPlanetArchive(
    const MappedReadOnlyFile& mappedFile, const std::filesystem::path& archivePath);

// Maps the `.drvplanet` file once and validates header, footer, optional dictionary, and checkpoint index zero-copy.
[[nodiscard]] std::expected<PlanetArchiveSummary, std::string> inspectPlanetArchive(
    const std::filesystem::path& archivePath);

// Extracts an owning copy of an archive's embedded Zstandard dictionary (returns `nullptr` when none is embedded).
[[nodiscard]] std::expected<std::shared_ptr<const ZstdDictionaryCodec>, std::string> loadArchiveEmbeddedDictionary(
    const MappedReadOnlyFile& mappedFile, const PlanetArchiveHeader& header,
    int prewarmCompressionLevel = defaultArchiveCompressionLevel);

// Reads the raw zstd-compressed payload bytes of an existing checkpoint entry using zero-copy mmap slicing.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> readRawCompressedCheckpointPayload(
    const std::filesystem::path& archivePath, const PlanetArchiveCheckpointEntry& entry,
    core::WorkQueue* workQueue = nullptr);

// Maps the `.drvplanet` archive once via `MappedReadOnlyFile`, verifies header/index/payload checksums zero-copy,
// decompresses directly from the mapped pages (using zero-copy `ZSTD_createDDict_byReference` when embedded),
// reconstructs the shared `VoronoiSphereGrid`, and validates physical state.
[[nodiscard]] std::expected<LoadedPlanetCheckpoint, std::string> loadPlanetCheckpoint(
    const std::filesystem::path& archivePath, std::optional<std::uint64_t> requestedStep = std::nullopt,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::planetPersistence
