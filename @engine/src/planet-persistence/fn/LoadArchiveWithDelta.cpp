#include "planet-persistence/fn/DirtyChunkDeltaAutosave.hpp"

#include "planet-persistence/fn/PlanetArchiveIo.hpp"

#include <chrono>
#include <system_error>

namespace derivean::engine::planetPersistence {

std::expected<LoadedArchiveWithDelta, std::string> loadArchiveWithDeltaAutosave(
    const std::filesystem::path& archivePath, std::optional<std::uint64_t> requestedStep,
    const std::optional<std::filesystem::path>& deltaPathOverride, core::WorkQueue* workQueue,
    const ZstdDictionaryCodec* decompressionDictionary) {
    auto baseCheckpoint = loadPlanetCheckpoint(archivePath, requestedStep, workQueue);
    if (!baseCheckpoint) {
        return std::unexpected(std::move(baseCheckpoint.error()));
    }

    LoadedArchiveWithDelta result{
        .baseCheckpoint = std::move(*baseCheckpoint),
        .deltaState =
            CoalescedDirtyChunkDeltaState{
                .planetIdentityHash = {},
                .baseCheckpointStep = 0U,
                .baseSnapshotRevision = 0U,
            },
        .recoveryStatus = DeltaAutosaveRecoveryStatus::NoDeltaPresent,
    };
    result.deltaState.planetIdentityHash = result.baseCheckpoint.header.planetIdentityHash;
    result.deltaState.baseCheckpointStep = result.baseCheckpoint.entry.step;
    result.deltaState.baseSnapshotRevision = result.baseCheckpoint.entry.revision;

    const std::filesystem::path deltaPath =
        deltaPathOverride.has_value() ? *deltaPathOverride : deriveDeltaAutosavePath(archivePath);
    std::error_code existsError;
    if (!std::filesystem::exists(deltaPath, existsError) || existsError) {
        return result;
    }

    const auto deltaStartClock = std::chrono::steady_clock::now();
    auto replayedDelta = loadDirtyChunkDeltaAutosave(deltaPath, result.baseCheckpoint.header.planetIdentityHash,
                                                     result.baseCheckpoint.entry.step, decompressionDictionary);
    const auto deltaEndClock = std::chrono::steady_clock::now();
    result.deltaReplayMilliseconds = std::chrono::duration<double, std::milli>(deltaEndClock - deltaStartClock).count();

    if (!replayedDelta) {
        result.recoveryStatus = DeltaAutosaveRecoveryStatus::CorruptDeltaIgnored;
        result.recoveryDiagnostic = std::move(replayedDelta.error());
        return result;
    }
    if (replayedDelta->baseSnapshotRevision != result.baseCheckpoint.entry.revision) {
        result.recoveryStatus = DeltaAutosaveRecoveryStatus::CorruptDeltaIgnored;
        result.recoveryDiagnostic = "Delta autosave snapshot revision disagrees with loaded planet checkpoint";
        return result;
    }

    result.deltaState = std::move(*replayedDelta);
    result.recoveryStatus = DeltaAutosaveRecoveryStatus::AppliedCleanly;
    return result;
}

} // namespace derivean::engine::planetPersistence
