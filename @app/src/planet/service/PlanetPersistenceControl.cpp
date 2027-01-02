// Cohesive PlanetControl persistence orchestrator (253 lines): handles `.drvplanet` archive and `.drvsession`
// save/load lifecycle, archive listing, and post-load orbital/surface session restoration.
#include "planet/service/PlanetControl.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/ArchiveChecksums.hpp"
#include "planet-persistence/fn/PlanetArchiveIo.hpp"
#include "planet-persistence/fn/SerializePlayerSession.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-storage/fn/ResolvePlanetStoragePaths.hpp"
#include "planet/fn/RestoreSurfaceExplorerSession.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <algorithm>
#include <filesystem>
#include <system_error>
#include <utility>

namespace derivean::application {

void PlanetControl::setStorageDirectoryOverride(std::optional<std::filesystem::path> directory) {
    storage_.storageDirectoryOverride = std::move(directory);
    ++storage_.storageGeneration;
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
    const RecordedRunCheckpointMetadata recorded = storage_.checkpointRecorder->snapshotMetadata();

    std::error_code targetExistsError;
    std::error_code sourceExistsError;
    std::error_code equivalentError;
    const bool matchesLoadedArchiveFile =
        recorded.sourceArchivePath.has_value() &&
        std::filesystem::exists(resolvedPaths->archivePath, targetExistsError) && !targetExistsError &&
        std::filesystem::exists(*recorded.sourceArchivePath, sourceExistsError) && !sourceExistsError &&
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
        auto written = storage_.checkpointRecorder->writeArchiveWithCurrentSnapshot(
            resolvedPaths->archivePath, status.configuration, snapshot, ensureInteractiveWorkQueue());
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
        .surfaceDayNightTimeScalePreset = static_cast<std::uint32_t>(
            surfaceSession_.surface.liveTimePlaying ? surfaceSession_.surface.dayNightTimeScalePreset
                                                    : surfaceSession_.surface.resumedDayNightTimeScalePreset),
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
    ++storage_.storageGeneration;
    return outcome;
}

std::expected<PlanetStorageOutcome, std::string> PlanetControl::loadPlanetArchive(const PlanetStorageTarget& target) {
    using namespace engine::planetPersistence;
    auto resolvedPaths = resolvePlanetStoragePaths(target, storage_.storageDirectoryOverride);
    if (!resolvedPaths) {
        return std::unexpected(std::move(resolvedPaths.error()));
    }
    std::error_code archiveExistsError;
    if (!std::filesystem::exists(resolvedPaths->archivePath, archiveExistsError) || archiveExistsError) {
        return std::unexpected("Saved planet archive does not exist.");
    }

    auto summary = inspectPlanetArchive(resolvedPaths->archivePath);
    if (!summary) {
        return std::unexpected(std::move(summary.error()));
    }

    const std::filesystem::path sessionPath = resolveSessionPathForArchive(
        *resolvedPaths, summary->header.planetIdentityHash, storage_.storageDirectoryOverride);
    std::optional<PlayerSessionState> sessionState;
    std::error_code sessionExistsError;
    if (std::filesystem::exists(sessionPath, sessionExistsError) && !sessionExistsError) {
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
        if (viewport_.view.selection.has_value() &&
            (!updatedStatus.snapshot || updatedStatus.snapshot->columns() == nullptr ||
             viewport_.view.selection->columnIndex >= updatedStatus.snapshot->columns()->columnCount())) {
            viewport_.view.selection.reset();
        }
        viewport_.inspectorVisible = sessionState->inspectorVisible;
        invalidatePreparedFrame();

        if (sessionState->surfaceActive && isSurfaceLandingUnlocked() && updatedStatus.snapshot) {
            const double radiusMeters = updatedStatus.snapshot->reference.meanSurfaceRadiusMeters;
            const auto& savedExplorer = sessionState->surfaceExplorer;
            const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(savedExplorer, radiusMeters);
            const core::Vector3Double targetDirection{direction.x, direction.y, direction.z};
            if (auto entered = enterLocalSurface(targetDirection, savedExplorer.flying,
                                                 std::max(0.0, savedExplorer.altitudeMeters), savedExplorer.yawRadians,
                                                 savedExplorer.pitchRadians, sessionState->surfaceLocalElapsedSeconds);
                entered) {
                applyRestoredSurfaceExplorerState(surfaceSession_, savedExplorer, *updatedStatus.snapshot);
                markSurfaceSynchronizedWithSnapshot(*updatedStatus.snapshot);
                invalidatePreparedFrame();

                const auto cruiseStatus = setSurfaceCruiseSpeed(sessionState->surfaceCruiseMetersPerSecond);
                if (sessionState->surfaceDayNightTimeScalePreset <=
                    static_cast<std::uint32_t>(engine::liveSurfaceTime::DayNightTimeScalePreset::TimeLapse)) {
                    const auto timeScaleStatus =
                        setSurfaceDayNightTimeScalePreset(static_cast<engine::liveSurfaceTime::DayNightTimeScalePreset>(
                            sessionState->surfaceDayNightTimeScalePreset));
                    static_cast<void>(timeScaleStatus.has_value());
                }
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
    ++storage_.storageGeneration;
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
