#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "conductive-layer-column/schema/ConductiveLayer.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <span>

namespace derivean::simulation::layeredSkinThermoelasticity {

// Read the connected solid interval only, using the radiating boundary and thermal layer centers.
[[nodiscard]] thermoelasticRestraint::ThermoelasticSection readLayeredSkinThermoelasticSection(
    std::span<const conductiveLayerColumn::ConductiveLayer> layers,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    double surfaceTemperatureKelvin, double expansionPerKelvin, double youngModulusPascals);

} // namespace derivean::simulation::layeredSkinThermoelasticity
