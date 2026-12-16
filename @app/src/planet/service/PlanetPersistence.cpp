#include "planet/service/PlanetControl.hpp"

#include "planet-file/fn/PlanetFile.hpp"
#include "surface-flow-patch/fn/ArchivePersistentSurfaceFlowStore.hpp"

#include <cstddef>
#include <filesystem>
#include <memory>
#include <system_error>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

constexpr std::size_t maximumSurfaceFlowSidecarBytes = 64U * 1024U * 1024U;

[[nodiscard]] std::vector<std::byte> encodeActiveSurfaceFlowSidecar(
    const engine::planetRun::Status& status,
    const engine::surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore) {
    if (surfaceFlowStore == nullptr || !status.snapshot || !status.snapshot->sample ||
        !status.snapshot->sample->matter || !status.snapshot->sample->matter->fields) {
        return {};
    }
    if (surfaceFlowStore->sourceRunIdentity != status.snapshot->runIdentity ||
        surfaceFlowStore->sourceMatterRevision != status.snapshot->sample->matter->fields->revision) {
        return {};
    }
    if (surfaceFlowStore->tiles.empty() && surfaceFlowStore->archivedTiles.empty()) {
        return {};
    }
    auto encoded = engine::surfaceFlowPatch::encodePersistentSurfaceFlowStore(*surfaceFlowStore);
    if (!encoded) {
        return {};
    }
    return std::move(*encoded);
}

void finalizeSurfaceFlowSidecar(
    PendingSurfaceFlowSidecar& pending, OperationPhase phase,
    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot, core::WorkQueue* workQueue,
    std::unique_ptr<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>& surfaceFlowStore) {
    const PendingSurfaceFlowSidecar completed = std::move(pending);
    pending = {};
    if (phase != OperationPhase::succeeded) {
        return;
    }
    if (completed.kind == OperationKind::save) {
        if (!completed.encodedBytes.empty()) {
            const auto written =
                engine::planetFile::writePlanetFileAtomically(completed.sidecarPath, completed.encodedBytes);
            if (!written) {
                std::error_code removeErrorCode;
                std::filesystem::remove(completed.sidecarPath, removeErrorCode);
            }
        } else {
            std::error_code errorCode;
            std::filesystem::remove(completed.sidecarPath, errorCode);
        }
        return;
    }
    if (!snapshot) {
        return;
    }
    std::error_code errorCode;
    if (!std::filesystem::is_regular_file(completed.sidecarPath, errorCode) || errorCode) {
        return;
    }
    const auto bytes = engine::planetFile::readPlanetFile(completed.sidecarPath, maximumSurfaceFlowSidecarBytes);
    if (!bytes || bytes->empty()) {
        return;
    }
    auto decoded = engine::surfaceFlowPatch::decodePersistentSurfaceFlowStore(*bytes, *snapshot, workQueue, true);
    if (decoded) {
        surfaceFlowStore = std::make_unique<engine::surfaceFlowPatch::PersistentSurfaceFlowStore>(std::move(*decoded));
    }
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
    std::vector<std::byte> encodedSidecar{};
    if (kind == OperationKind::save) {
        encodedSidecar = encodeActiveSurfaceFlowSidecar(read(), surfaceFlowStore_.get());
    }
    auto accepted =
        kind == OperationKind::save ? storage_.savePlanet(std::move(*path)) : storage_.loadPlanet(std::move(*path));
    if (!accepted) {
        return std::unexpected(std::move(accepted.error()));
    }
    pendingSurfaceFlowSidecar_ = PendingSurfaceFlowSidecar{
        .active = true,
        .operationNumber = *accepted,
        .kind = kind,
        .sidecarPath = sidecarPath,
        .encodedBytes = std::move(encodedSidecar),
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
        finalizeSurfaceFlowSidecar(pendingSurfaceFlowSidecar_, operation->phase, status.snapshot,
                                   surfaceFlowWorkQueue_.get(), surfaceFlowStore_);
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    return runIdentity;
}

PlanetControl::StorageStatus PlanetControl::readWithStorage() const {
    return storage_.read();
}

} // namespace derivean::application
