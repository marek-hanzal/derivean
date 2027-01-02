#pragma once

#include "planet-persistence/schema/DirtySurfaceChunkDelta.hpp"
#include "planet-persistence/schema/LoadedPlanetCheckpoint.hpp"
#include "planet-persistence/schema/PlayerSessionState.hpp"
#include "planet-persistence/schema/SurfaceChunkKey.hpp"
#include "planet-persistence/schema/SurfaceEditDeltaRecord.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

// Single incremental delta frame written during one dirty-chunk autosave cycle.
struct DirtyChunkDeltaFrame {
    std::array<std::uint8_t, 32> planetIdentityHash{};
    std::uint64_t baseCheckpointStep = 0U;
    std::uint64_t baseSnapshotRevision = 0U;
    std::uint64_t deltaGeneration = 0U;
    std::vector<DirtySurfaceChunkDelta> dirtyChunks{};
    std::vector<SurfaceEditDeltaRecord> appendedSurfaceEditDeltas{};
    std::optional<PlayerSessionState> playerSession{};
};

// Canonical coalesced state produced by replaying one or more `.drvdelta` frames in chronological generation order.
struct CoalescedDirtyChunkDeltaState {
    std::array<std::uint8_t, 32> planetIdentityHash{};
    std::uint64_t baseCheckpointStep = 0U;
    std::uint64_t baseSnapshotRevision = 0U;
    std::uint64_t latestGeneration = 0U;
    std::uint32_t replayedRecordCount = 0U;
    std::map<SurfaceChunkKey, DirtySurfaceChunkDelta> chunkDeltas{};
    std::vector<SurfaceEditDeltaRecord> surfaceEditDeltas{};
    std::optional<PlayerSessionState> latestPlayerSession{};
};

enum class DeltaAutosaveRecoveryStatus : std::uint8_t {
    NoDeltaPresent = 0U,
    AppliedCleanly = 1U,
    CorruptDeltaIgnored = 2U,
};

struct DirtyChunkDeltaAutosaveReport {
    std::filesystem::path deltaFilePath{};
    std::uint64_t savedGeneration = 0U;
    std::size_t dirtyChunkCount = 0U;
    std::size_t appendedEditDeltaCount = 0U;
    std::uint32_t totalRecordCount = 0U;
    std::uint64_t uncompressedFrameBytes = 0U;
    std::uint64_t compressedFrameBytes = 0U;
    std::uint64_t totalSidecarFileBytes = 0U;
    double elapsedMilliseconds = 0.0;
    bool usedSurfaceDictionary = false;
    bool wroteDeltaToDisk = false;
};

struct LoadedArchiveWithDelta {
    LoadedPlanetCheckpoint baseCheckpoint{};
    CoalescedDirtyChunkDeltaState deltaState{};
    DeltaAutosaveRecoveryStatus recoveryStatus = DeltaAutosaveRecoveryStatus::NoDeltaPresent;
    std::string recoveryDiagnostic{};
    double deltaReplayMilliseconds = 0.0;
};

} // namespace derivean::engine::planetPersistence
