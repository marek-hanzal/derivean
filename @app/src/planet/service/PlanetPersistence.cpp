#include "planet/service/PlanetControl.hpp"

#include <filesystem>
#include <system_error>
#include <utility>

namespace derivean::application {
namespace {

using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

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
    auto accepted =
        kind == OperationKind::save ? storage_.savePlanet(std::move(*path)) : storage_.loadPlanet(std::move(*path));
    if (!accepted) {
        return std::unexpected(std::move(accepted.error()));
    }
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
    const std::uint64_t runIdentity = read().runIdentity;
    if (runIdentity != viewRunIdentity_) {
        resetView(runIdentity);
    }
    static_cast<void>(pollAsynchronousSurfaceFlowCatchUp());
    return runIdentity;
}

PlanetControl::StorageStatus PlanetControl::readWithStorage() const {
    return storage_.read();
}

} // namespace derivean::application
