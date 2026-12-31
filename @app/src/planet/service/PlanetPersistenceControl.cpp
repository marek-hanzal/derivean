#include "planet/service/PlanetControl.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/fn/SerializePlayerSession.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-storage/fn/ResolvePlanetStoragePaths.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <filesystem>
#include <utility>

namespace derivean::application {

void PlanetControl::setStorageDirectoryOverride(std::optional<std::filesystem::path> directory) {
    storage_.storageDirectoryOverride = std::move(directory);
}

std::vector<DiscoveredPlanetArchive> PlanetControl::listSavedPlanetArchives() const {
    return discoverAvailablePlanetArchives(storage_.storageDirectoryOverride);
}

std::expected<PlanetStorageOutcome, std::string> PlanetControl::savePlanetArchive(const PlanetStorageTarget& target) {
    using namespace engine::planetPersistence;
    if (target.checkpointStep.has_value()) {
        return std::unexpected("checkpointStep is supported only when loading a planet archive.");
    }
    const auto status = read();
    if (status.phase == engine::planetRun::Phase::empty || !status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No committed planet available to save.");
    }

    auto resolvedPaths = resolvePlanetStoragePaths(target, storage_.storageDirectoryOverride);
    if (!resolvedPaths) {
        return std::unexpected(std::move(resolvedPaths.error()));
    }

    const auto& snapshot = *status.snapshot;
    const auto currentIdentityHash =
        computePlanetIdentityHash(status.configuration, engine::planetRun::planetSimulationVersion, snapshot.version);
    const std::uint64_t currentStep = snapshot.sample->time.step;
    const std::uint64_t currentRevision = snapshot.revision();
    const RecordedRunCheckpoints recorded = storage_.checkpointRecorder->snapshotRecordedState();

    std::error_code equivalentError;
    const bool matchesLoadedArchiveFile =
        recorded.sourceArchivePath.has_value() && std::filesystem::exists(resolvedPaths->archivePath) &&
        std::filesystem::exists(*recorded.sourceArchivePath) &&
        std::filesystem::equivalent(resolvedPaths->archivePath, *recorded.sourceArchivePath, equivalentError) &&
        !equivalentError;
    const bool archiveAlreadyImmutableAtCurrentState =
        matchesLoadedArchiveFile && recorded.sourcePlanetIdentityHash == currentIdentityHash &&
        recorded.loadedCheckpointStep == currentStep && recorded.loadedSnapshotRevision == currentRevision;

    PlanetArchiveSummary summary{};
    bool archiveMutated = false;
    if (archiveAlreadyImmutableAtCurrentState) {
        auto inspected = inspectPlanetArchive(resolvedPaths->archivePath);
        if (!inspected) {
            return std::unexpected(std::move(inspected.error()));
        }
        summary = std::move(*inspected);
    } else {
        auto written = storage_.checkpointRecorder->writeArchiveWithCurrentSnapshot(resolvedPaths->archivePath,
                                                                                    status.configuration, snapshot);
        if (!written) {
            return std::unexpected(std::move(written.error()));
        }
        summary = std::move(*written);
        archiveMutated = true;
        PlanetArchiveCheckpointEntry currentEntry{};
        for (auto iterator = summary.checkpoints.rbegin(); iterator != summary.checkpoints.rend(); ++iterator) {
            if (iterator->step == currentStep && iterator->revision == currentRevision) {
                currentEntry = *iterator;
                break;
            }
        }
        storage_.checkpointRecorder->resetForLoadedArchive(status.runIdentity, resolvedPaths->archivePath,
                                                           summary.header, currentEntry);
    }

    const std::filesystem::path sessionPath = resolveSessionPathForArchive(
        *resolvedPaths, summary.header.planetIdentityHash, storage_.storageDirectoryOverride);
    const PlayerSessionState sessionState{
        .planetIdentityHash = summary.header.planetIdentityHash,
        .checkpointStep = currentStep,
        .snapshotRevision = currentRevision,
        .orbitalView = viewport_.view,
        .inspectorVisible = viewport_.inspectorVisible,
        .surfaceActive = surfaceSession_.surface.active,
        .surfaceExplorer = surfaceSession_.surface.explorer,
        .surfaceCruiseMetersPerSecond = surfaceSession_.surface.cruiseMetersPerSecond,
        .surfaceLocalElapsedSeconds = surfaceSession_.surface.localElapsedSeconds,
        .surfaceLiveTimePlaying = surfaceSession_.surface.liveTimePlaying,
        .surfaceFlashlightMode = static_cast<std::uint32_t>(surfaceSession_.surface.flashlightMode),
        .liveSurfaceEditDeltas = storage_.liveSurfaceEditDeltas,
    };
    if (auto savedSession = savePlayerSession(sessionPath, sessionState); !savedSession) {
        return std::unexpected(std::move(savedSession.error()));
    }

    PlanetStorageOutcome outcome{
        .archivePath = resolvedPaths->archivePath,
        .sessionPath = sessionPath,
        .planetIdentityHexadecimal = formatSha256Hexadecimal(summary.header.planetIdentityHash),
        .checkpointStep = currentStep,
        .checkpointCount = static_cast<std::uint64_t>(summary.checkpoints.size()),
        .totalArchiveSizeBytes = summary.totalFileSizeBytes,
        .loadDurationMilliseconds = 0.0,
        .archiveMutated = archiveMutated,
    };
    storage_.lastStorageOutcome = outcome;
    return outcome;
}

std::expected<PlanetStorageOutcome, std::string> PlanetControl::loadPlanetArchive(const PlanetStorageTarget& target) {
    using namespace engine::planetPersistence;
    auto resolvedPaths = resolvePlanetStoragePaths(target, storage_.storageDirectoryOverride);
    if (!resolvedPaths) {
        return std::unexpected(std::move(resolvedPaths.error()));
    }
    if (!std::filesystem::exists(resolvedPaths->archivePath)) {
        return std::unexpected("Saved planet archive does not exist.");
    }

    auto summary = inspectPlanetArchive(resolvedPaths->archivePath);
    if (!summary) {
        return std::unexpected(std::move(summary.error()));
    }

    const std::filesystem::path sessionPath = resolveSessionPathForArchive(
        *resolvedPaths, summary->header.planetIdentityHash, storage_.storageDirectoryOverride);
    std::optional<PlayerSessionState> sessionState;
    if (std::filesystem::exists(sessionPath)) {
        if (auto loadedSession = loadPlayerSession(sessionPath, summary->header.planetIdentityHash); loadedSession) {
            sessionState = std::move(*loadedSession);
        }
    }

    std::optional<std::uint64_t> effectiveStep = target.checkpointStep;
    if (!effectiveStep.has_value() && sessionState.has_value()) {
        for (const auto& entry : summary->checkpoints) {
            if (entry.step == sessionState->checkpointStep) {
                effectiveStep = sessionState->checkpointStep;
                break;
            }
        }
    }

    auto loaded = loadPlanetCheckpoint(resolvedPaths->archivePath, effectiveStep, ensureInteractiveWorkQueue());
    if (!loaded) {
        return std::unexpected(std::move(loaded.error()));
    }

    if (auto restored = run_.restore(loaded->configuration, loaded->snapshot, loaded->entry.step); !restored) {
        return std::unexpected(std::move(restored.error()));
    }
    const auto updatedStatus = read();
    storage_.checkpointRecorder->resetForLoadedArchive(updatedStatus.runIdentity, resolvedPaths->archivePath,
                                                       loaded->header, loaded->entry);
    resetView(updatedStatus.runIdentity);
    storage_.liveSurfaceEditDeltas.clear();

    if (sessionState.has_value()) {
        storage_.liveSurfaceEditDeltas = sessionState->liveSurfaceEditDeltas;
        viewport_.view = sessionState->orbitalView;
        viewport_.inspectorVisible = sessionState->inspectorVisible;
        invalidatePreparedFrame();

        if (sessionState->surfaceActive && isSurfaceLandingUnlocked() && updatedStatus.snapshot) {
            const double radiusMeters = updatedStatus.snapshot->reference.meanSurfaceRadiusMeters;
            const auto direction =
                engine::surfaceExplorer::surfaceExplorerDirection(sessionState->surfaceExplorer, radiusMeters);
            const core::Vector3Double targetDirection{direction.x, direction.y, direction.z};
            if (auto entered = enterLocalSurface(targetDirection, sessionState->surfaceExplorer.flying,
                                                 std::max(0.0, sessionState->surfaceExplorer.altitudeMeters),
                                                 sessionState->surfaceExplorer.yawRadians,
                                                 sessionState->surfaceExplorer.pitchRadians,
                                                 sessionState->surfaceLocalElapsedSeconds);
                entered) {
                const auto cruiseStatus = setSurfaceCruiseSpeed(sessionState->surfaceCruiseMetersPerSecond);
                const auto liveTimeStatus = setSurfaceLiveTimePlaying(sessionState->surfaceLiveTimePlaying);
                static_cast<void>(cruiseStatus.has_value() && liveTimeStatus.has_value());
                if (sessionState->surfaceFlashlightMode <=
                    static_cast<std::uint32_t>(render::world::SurfaceFlashlightMode::Flood)) {
                    const auto flashlightStatus = setSurfaceFlashlightMode(
                        static_cast<render::world::SurfaceFlashlightMode>(sessionState->surfaceFlashlightMode));
                    static_cast<void>(flashlightStatus.has_value());
                }
            }
        }
    }

    PlanetStorageOutcome outcome{
        .archivePath = resolvedPaths->archivePath,
        .sessionPath = sessionPath,
        .planetIdentityHexadecimal = formatSha256Hexadecimal(loaded->header.planetIdentityHash),
        .checkpointStep = loaded->entry.step,
        .checkpointCount = static_cast<std::uint64_t>(summary->checkpoints.size()),
        .totalArchiveSizeBytes = summary->totalFileSizeBytes,
        .loadDurationMilliseconds = loaded->loadDurationMilliseconds,
        .archiveMutated = false,
    };
    storage_.lastStorageOutcome = outcome;
    return outcome;
}

PlanetControl::Result PlanetControl::savePlanet(std::optional<std::string_view> slot) {
    PlanetStorageTarget target{};
    if (slot.has_value()) {
        target.slotName = std::string(*slot);
    }
    auto outcome = savePlanetArchive(target);
    if (!outcome) {
        return std::unexpected(std::move(outcome.error()));
    }
    return {};
}

PlanetControl::Result PlanetControl::loadPlanet(std::optional<std::string_view> slot) {
    PlanetStorageTarget target{};
    if (slot.has_value()) {
        target.slotName = std::string(*slot);
    }
    auto outcome = loadPlanetArchive(target);
    if (!outcome) {
        return std::unexpected(std::move(outcome.error()));
    }
    return {};
}

} // namespace derivean::application
