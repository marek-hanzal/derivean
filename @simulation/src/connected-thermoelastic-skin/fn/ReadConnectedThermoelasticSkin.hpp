#pragma once

#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"
#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <span>

namespace derivean::simulation::connectedThermoelasticSkin {

// Returns true when every column has a solid layer connected to the exposed surface.
[[nodiscard]] bool readConnectedThermoelasticSkin(
    const layeredCoolingChannel::LayeredCoolingChannelState& state,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    double expansionPerKelvin, double youngModulusPascals, std::span<thermoelasticRestraint::ThermoelasticSection> sections) noexcept;

} // namespace derivean::simulation::connectedThermoelasticSkin
