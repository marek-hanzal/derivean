#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "planet-persistence/schema/DirtyChunkDeltaAutosaveTypes.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// Derives the sibling `.drvdelta` sidecar path for a `.drvplanet` archive path.
[[nodiscard]] std::filesystem::path deriveDeltaAutosavePath(const std::filesystem::path& archivePath);

// Atomically writes (or appends a new incremental frame to) a CRC-32 protected `.drvdelta` sidecar file using
// the domain-trained surface-delta `ZSTD_CDict` when available (`write temp -> rename`).
[[nodiscard]] std::expected<DirtyChunkDeltaAutosaveReport, std::string> writeDirtyChunkDeltaAutosave(
    const std::filesystem::path& deltaPath, const DirtyChunkDeltaFrame& frame, bool appendToExistingDelta = false,
    int compressionLevel = defaultArchiveCompressionLevel, const ZstdDictionaryCodec* compressionDictionary = nullptr,
    FileDurabilityMode durabilityMode = FileDurabilityMode::AtomicRenameBuffered);

// Maps a `.drvdelta` sidecar zero-copy via `MappedReadOnlyFile`, verifies file/record CRC-32 checksums and
// overflow-safe bounds, decompresses using `ZSTD_DDict`, and coalesces all frames chronologically.
[[nodiscard]] std::expected<CoalescedDirtyChunkDeltaState, std::string> loadDirtyChunkDeltaAutosave(
    const std::filesystem::path& deltaPath,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash = std::nullopt,
    std::optional<std::uint64_t> expectedBaseCheckpointStep = std::nullopt,
    const ZstdDictionaryCodec* decompressionDictionary = nullptr);

// Loads the immutable `.drvplanet` base checkpoint zero-copy and replays any matching `.drvdelta` sidecar with
// exact bitwise parity; corrupt or mismatched delta files trigger graceful self-recovery to the intact base archive.
[[nodiscard]] std::expected<LoadedArchiveWithDelta, std::string> loadArchiveWithDeltaAutosave(
    const std::filesystem::path& archivePath, std::optional<std::uint64_t> requestedStep = std::nullopt,
    const std::optional<std::filesystem::path>& deltaPathOverride = std::nullopt, core::WorkQueue* workQueue = nullptr,
    const ZstdDictionaryCodec* decompressionDictionary = nullptr);

} // namespace derivean::engine::planetPersistence
