#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "conductive-layer-column/schema/ConductiveLayer.hpp"
#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

namespace derivean::simulation::conductiveLayerColumn {

[[nodiscard]] inline double layerTemperatureKelvin(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return coolingChannel::temperatureFromSpecificEnthalpy(layer.enthalpyJoules / layer.massKilograms, properties.material);
}

[[nodiscard]] constexpr double layerThicknessMeters(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return layer.massKilograms / (properties.densityKilogramsPerCubicMeter * properties.areaSquareMeters);
}

[[nodiscard]] inline double layerLiquidMassKilograms(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return layer.massKilograms * phaseChange::computeMeltFraction(layerTemperatureKelvin(layer, properties), properties.material.phase);
}

[[nodiscard]] inline std::optional<double> readRadiatingBoundaryKelvin(
    const ConductiveLayer& topLayer, const ConductiveColumnProperties& properties) noexcept {
    return radiatingSurface::solveRadiatingSurfaceTemperature(layerTemperatureKelvin(topLayer, properties),
        0.5 * layerThicknessMeters(topLayer, properties) / properties.conductivityWattsPerMeterKelvin, properties.material.emissivity);
}

} // namespace derivean::simulation::conductiveLayerColumn
