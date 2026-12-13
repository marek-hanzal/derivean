#pragma once

#include "fault-survey/schema/FaultSurvey.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include "thermal-contact/fn/ThermalContacts.hpp"
#include <utility>

namespace derivean::simulation::planet {

// Construction and cold restoration derive the same reference. A change of
// backing store alone preserves the immutable inventory's physical content.
[[nodiscard]] inline std::shared_ptr<const PlanetMaterials> buildPlanetMaterials(
    world::MaterialInventory inventory, std::optional<HydrostaticProfile> profile) {
    if (!profile || !inventory.grid) {
        return {};
    }
    auto contacts = thermalContacts(*inventory.grid);
    auto network = buildMantleNetwork(*inventory.grid, *profile);
    if (!contacts || !network) {
        return {};
    }
    auto survey = std::make_shared<FaultSurvey>();
    survey->tracesByCell.resize(inventory.grid->totalCellCount);
    return std::make_shared<const PlanetMaterials>(
        std::make_shared<const world::MaterialInventory>(std::move(inventory)),
        std::make_shared<const HydrostaticProfile>(std::move(*profile)),
        std::make_shared<const std::vector<ThermalContact>>(std::move(*contacts)), nullptr, std::move(network),
        std::move(survey));
}

} // namespace derivean::simulation::planet
