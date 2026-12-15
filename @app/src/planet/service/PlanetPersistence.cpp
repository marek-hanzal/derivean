#include "planet/fn/PlanetSlot.hpp"
#include "planet/service/PlanetControl.hpp"
#include <utility>

namespace derivean::application {
using engine::planetStorage::OperationKind;

PlanetControl::PlanetControl() : PlanetControl(render::prepareFlightTerrain) {
}

PlanetControl::PlanetControl(LocalTerrainControl::FlightBuilder build, LocalTerrainControl::CoverageBuilder coverage)
    : storage_(run_, engine::planetStorage::planetCodec()), localTerrain_(std::move(build), std::move(coverage)) {
}

void PlanetControl::prepareStorage(std::expected<PlanetSlotDirectories, std::string> directories) {
    directories_ = std::move(directories);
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
    const auto runIdentity = read().runIdentity;
    if (runIdentity != viewRunIdentity_) {
        resetView(runIdentity);
    }
    return runIdentity;
}

PlanetControl::StorageStatus PlanetControl::readWithStorage() const {
    return storage_.read();
}
} // namespace derivean::application
