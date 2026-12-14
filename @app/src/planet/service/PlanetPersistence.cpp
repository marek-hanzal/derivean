#include "planet/fn/PlanetSlot.hpp"
#include "planet/service/PlanetControl.hpp"

namespace derivean::application {
using engine::planetStorage::OperationKind;

PlanetControl::PlanetControl() : storage_(run_, engine::planetStorage::planetCodec()) {
}

void PlanetControl::prepareStorage() {
    directories_ = preparePlanetSlotDirectories();
}

PlanetControl::Result PlanetControl::savePlanet(std::optional<std::string_view> slot) {
    return requestStorage(OperationKind::save, slot);
}

PlanetControl::Result PlanetControl::loadPlanet(std::optional<std::string_view> slot) {
    return requestStorage(OperationKind::load, slot);
}

PlanetControl::Result PlanetControl::requestStorage(OperationKind kind, std::optional<std::string_view> slot) {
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
