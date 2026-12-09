#include "connected-thermoelastic-skin/fn/ReadConnectedThermoelasticSkin.hpp"

#include "conductive-layer-column/fn/ReadConductiveLayer.hpp"
#include "layered-skin-thermoelasticity/fn/ReadLayeredSkinThermoelasticSection.hpp"

namespace derivean::simulation::connectedThermoelasticSkin {

bool readConnectedThermoelasticSkin(
    const layeredCoolingChannel::LayeredCoolingChannelState& state,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    double expansionPerKelvin, double youngModulusPascals, std::span<thermoelasticRestraint::ThermoelasticSection> sections) noexcept {
    if (sections.empty() || sections.size() != state.columns.size()) return false;
    for (std::size_t index = 0; index < sections.size(); ++index) {
        const auto& column = state.columns[index];
        if (column.empty()) return false;
        const auto surface = conductiveLayerColumn::readRadiatingBoundaryKelvin(column.front(), properties);
        if (!surface) return false;
        sections[index] = layeredSkinThermoelasticity::readLayeredSkinThermoelasticSection(
            column, properties, *surface, expansionPerKelvin, youngModulusPascals);
        if (!(sections[index].thicknessMeters > 0.0)) return false;
    }
    return true;
}

} // namespace derivean::simulation::connectedThermoelasticSkin
