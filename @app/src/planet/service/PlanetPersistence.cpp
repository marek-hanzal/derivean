#include "planet/service/PlanetControl.hpp"

#include "planet-archive/fn/ComputeSha256Digest.hpp"
#include "planet-file/fn/PlanetFile.hpp"
#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"

#include <cstddef>
#include <expected>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;
using engine::planetStorage::SidecarPayload;

[[nodiscard]] std::expected<SidecarPayload, std::string> prepareSurfaceFlowSidecarPayload(
    const engine::planetRun::Status& status,
    const engine::surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore,
    const std::filesystem::path& sidecarPath) {
    SidecarPayload payload{.path = sidecarPath};
    if (surfaceFlowStore == nullptr || !status.snapshot || !status.snapshot->sample ||
        !status.snapshot->sample->matter || !status.snapshot->sample->matter->fields) {
        return payload;
    }
    const std::uint64_t matterRevision = status.snapshot->sample->matter->fields->revision;
    if (surfaceFlowStore->sourceRunIdentity != status.snapshot->runIdentity ||
        surfaceFlowStore->sourceMatterRevision != matterRevision) {
        return payload;
    }
    if (surfaceFlowStore->tiles.empty() && surfaceFlowStore->archivedTiles.empty()) {
        return payload;
    }
    auto encoded = engine::surfaceFlowPatch::encodePersistentSurfaceFlowStore(
        *surfaceFlowStore, *status.snapshot, engine::surfaceFlowPatch::persistentSurfaceFlowMaximumArchiveBytes);
    if (!encoded) {
        return std::unexpected("Failed encoding persistent surface-flow sidecar: " + encoded.error());
    }
    payload.digestSha256 = engine::planetArchive::computeSha256Digest(*encoded);
    payload.expectedMatterRevision = matterRevision;
    payload.bytes = std::move(*encoded);
    return payload;
}

[[nodiscard]] std::expected<void, std::string> finalizeLoadedSurfaceFlowSidecar(
    PendingSurfaceFlowSidecar& pending, OperationPhase phase,
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot, core::WorkQueue* workQueue,
    std::unique_ptr<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>& surfaceFlowStore) {
    const PendingSurfaceFlowSidecar completed = std::move(pending);
    pending = {};
    if (phase != OperationPhase::succeeded || completed.kind != OperationKind::load || !snapshot) {
        return {};
    }

    const auto& expectedDigest = snapshot->expectedSurfaceFlowSidecarDigestSha256;
    const bool archiveExpectsSidecar = !engine::planetArchive::isZeroSha256Digest(expectedDigest);
    std::error_code errorCode;
    const bool sidecarFileExists = std::filesystem::is_regular_file(completed.sidecarPath, errorCode) && !errorCode;

    if (!archiveExpectsSidecar) {
        surfaceFlowStore.reset();
        if (sidecarFileExists) {
            return std::unexpected(
                "Unexpected surface-flow sidecar file does not match loaded planet archive (no sidecar expected)");
        }
        return {};
    }

    if (!sidecarFileExists) {
        surfaceFlowStore.reset();
        return std::unexpected("Missing required surface-flow sidecar file for loaded planet archive");
    }

    const auto bytes = engine::planetFile::readPlanetFile(
        completed.sidecarPath, engine::surfaceFlowPatch::persistentSurfaceFlowMaximumArchiveBytes);
    if (!bytes) {
        surfaceFlowStore.reset();
        return std::unexpected("Failed reading surface-flow sidecar: " + bytes.error());
    }
    if (bytes->empty()) {
        surfaceFlowStore.reset();
        return std::unexpected("Surface-flow sidecar file is empty");
    }
    if (engine::planetArchive::computeSha256Digest(*bytes) != expectedDigest) {
        surfaceFlowStore.reset();
        return std::unexpected("Surface-flow sidecar SHA-256 digest does not match the loaded planet archive (corrupt "
                               "or mismatched save)");
    }

    auto decoded = engine::surfaceFlowPatch::decodePersistentSurfaceFlowStore(
        *bytes, *snapshot, workQueue, true, engine::surfaceFlowPatch::persistentSurfaceFlowMaximumArchiveBytes);
    if (!decoded) {
        surfaceFlowStore.reset();
        return std::unexpected("Failed restoring surface-flow sidecar: " + decoded.error());
    }
    surfaceFlowStore = std::make_unique<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>(std::move(*decoded));
    return {};
}

} // namespace

PlanetControl::PlanetControl() : storage_(run_, engine::planetStorage::planetCodec()) {
}

void PlanetControl::prepareStorage(std::expected<PlanetSlotDirectories, std::string> directories) {
    directories_ = std::move(directories);
    refreshSavedPlanetAvailability();
}

bool PlanetControl::storageAvailable() const noexcept {
    return directories_.has_value();
}

bool PlanetControl::hasSavedPlanet() const noexcept {
    return hasSavedPlanet_;
}

void PlanetControl::refreshSavedPlanetAvailability() {
    hasSavedPlanet_ = false;
    if (!directories_) {
        return;
    }
    const auto defaultSlot = planetSlot(*directories_, std::nullopt);
    if (!defaultSlot) {
        return;
    }
    std::error_code errorCode;
    hasSavedPlanet_ = std::filesystem::is_regular_file(*defaultSlot, errorCode) && !errorCode;
}

PlanetControl::Result PlanetControl::savePlanet(std::optional<std::string_view> slot) {
    return requestStorage(OperationKind::save, slot);
}

PlanetControl::Result PlanetControl::loadPlanet(std::optional<std::string_view> slot) {
    return requestStorage(OperationKind::load, slot);
}

void PlanetControl::holdStorageForQuit(bool held) noexcept {
    storageHeldForQuit_ = held;
}

PlanetControl::Result PlanetControl::requestStorage(OperationKind kind, std::optional<std::string_view> slot) {
    if (storageHeldForQuit_) {
        return std::unexpected("Wait for the save result before starting another storage operation.");
    }
    if (!directories_) {
        return std::unexpected(directories_.error());
    }
    auto path = planetSlot(*directories_, slot);
    if (!path) {
        return std::unexpected(std::move(path.error()));
    }
    const auto sidecarPath = surfaceFlowSidecarPath(*path);
    sidecarStorageError_.reset();

    if (kind == OperationKind::save) {
        auto sidecarPayload = prepareSurfaceFlowSidecarPayload(read(), surfaceFlowStore_.get(), sidecarPath);
        if (!sidecarPayload) {
            return std::unexpected(std::move(sidecarPayload.error()));
        }
        auto accepted = storage_.savePlanet(std::move(*path), std::move(*sidecarPayload));
        if (!accepted) {
            return std::unexpected(std::move(accepted.error()));
        }
        pendingSurfaceFlowSidecar_ = {};
        return {};
    }

    auto accepted = storage_.loadPlanet(std::move(*path));
    if (!accepted) {
        return std::unexpected(std::move(accepted.error()));
    }
    pendingSurfaceFlowSidecar_ = PendingSurfaceFlowSidecar{
        .active = true,
        .operationNumber = *accepted,
        .kind = OperationKind::load,
        .sidecarPath = sidecarPath,
    };
    return {};
}

std::uint64_t PlanetControl::pumpStorage() {
    storage_.pump();
    const auto operation = storage_.read().operation;
    if (operation) {
        const std::pair currentState{operation->number, operation->phase};
        if (lastObservedStorageState_ != currentState) {
            lastObservedStorageState_ = currentState;
            if (operation->phase != OperationPhase::pending) {
                refreshSavedPlanetAvailability();
            }
        }
    }
    const auto status = read();
    const std::uint64_t runIdentity = status.runIdentity;
    if (runIdentity != viewRunIdentity_) {
        resetView(runIdentity);
    }
    if (pendingSurfaceFlowSidecar_.active && operation &&
        operation->number == pendingSurfaceFlowSidecar_.operationNumber &&
        operation->phase != OperationPhase::pending) {
        auto finalized = finalizeLoadedSurfaceFlowSidecar(pendingSurfaceFlowSidecar_, operation->phase, status.snapshot,
                                                          surfaceFlowWorkQueue_.get(), surfaceFlowStore_);
        if (!finalized) {
            sidecarStorageError_.emplace(operation->number, std::move(finalized.error()));
        }
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    return runIdentity;
}

PlanetControl::StorageStatus PlanetControl::readWithStorage() const {
    auto status = storage_.read();
    if (sidecarStorageError_ && status.operation && status.operation->number == sidecarStorageError_->first &&
        status.operation->phase == OperationPhase::succeeded) {
        status.operation->phase = OperationPhase::failed;
        status.operation->error = sidecarStorageError_->second;
    }
    return status;
}

} // namespace derivean::application
