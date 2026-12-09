#include "free-surface-thermal-onset/fn/ObserveFreeSurfaceThermalOnset.hpp"

#include "conductive-layer-column/fn/ReadConductiveLayer.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "layered-skin-thermoelasticity/fn/ReadLayeredSkinThermoelasticSection.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"
#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <array>

namespace derivean::application::freeSurfaceThermalOnset {

void observeFreeSurfaceThermalOnset(FreeSurfaceThermalOnsetHistory& history,
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, double elapsedSeconds) {
    using namespace freeSurfaceLab;
    using namespace simulation::thermoelasticRestraint;
    using namespace simulation::silicateElasticity;
    if (history.lowerStrengthOnset && history.upperStrengthOnset) return;
    if (state.columns.size() != channelCellCount) return;

    constexpr double youngModulus = forsteriteYoungModulusPascalsAt1200Kelvin;
    constexpr double expansionPerKelvin = forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin;
    std::array<ThermoelasticSection, channelCellCount> sections{};
    for (std::size_t cell = 0; cell < sections.size(); ++cell) {
        const auto& column = state.columns[cell];
        if (column.empty()) return;
        const auto surface = simulation::conductiveLayerColumn::readRadiatingBoundaryKelvin(column.front(), columnProperties);
        if (!surface) return;
        sections[cell] = simulation::layeredSkinThermoelasticity::readLayeredSkinThermoelasticSection(
            column, columnProperties, *surface, expansionPerKelvin, youngModulus);
        if (sections[cell].thicknessMeters <= 0.0) return;
    }

    const auto restraint = evaluateThermoelasticRestraint(sections, channelGeometry.cellLengthMeters, youngModulus);
    if (!restraint) return;
    history.hasConnectedSkin = true;
    using simulation::thermalFractureOnset::readThermalFractureOnset;
    if (!history.lowerStrengthOnset) {
        history.lowerStrengthOnset = readThermalFractureOnset(
            sections, *restraint, channelGeometry.widthMeters, lowerCoolingTensileStrengthPascals, elapsedSeconds);
    }
    if (!history.upperStrengthOnset) {
        history.upperStrengthOnset = readThermalFractureOnset(
            sections, *restraint, channelGeometry.widthMeters, upperCoolingTensileStrengthPascals, elapsedSeconds);
    }
}

} // namespace derivean::application::freeSurfaceThermalOnset
