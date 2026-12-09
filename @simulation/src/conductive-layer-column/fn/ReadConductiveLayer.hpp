#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "conductive-layer-column/schema/ConductiveLayer.hpp"
#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

namespace derivean::simulation::conductiveLayerColumn {

[[nodiscard]] inline double layerTemperatureKelvin(
    const ConductiveLayer& layer, const coolingChannel::CoolingChannelEnthalpyCurve& curve) noexcept {
    return coolingChannel::temperatureFromSpecificEnthalpy(layer.enthalpyJoules / layer.massKilograms, curve);
}

[[nodiscard]] inline double layerTemperatureKelvin(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return coolingChannel::temperatureFromSpecificEnthalpy(layer.enthalpyJoules / layer.massKilograms, properties.material);
}

[[nodiscard]] constexpr double layerThicknessMeters(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return layer.massKilograms / (properties.densityKilogramsPerCubicMeter * properties.areaSquareMeters);
}

[[nodiscard]] inline double layerLiquidMassKilograms(
    const ConductiveLayer& layer, double temperatureKelvin, const ConductiveColumnProperties& properties) noexcept {
    return layer.massKilograms * phaseChange::computeMeltFraction(temperatureKelvin, properties.material.phase);
}

[[nodiscard]] inline double layerLiquidMassKilograms(const ConductiveLayer& layer, const ConductiveColumnProperties& properties) noexcept {
    return layerLiquidMassKilograms(layer, layerTemperatureKelvin(layer, properties), properties);
}

[[nodiscard]] inline std::optional<double> readRadiatingBoundaryKelvin(
    double temperatureKelvin, double thicknessMeters, const ConductiveColumnProperties& properties) noexcept {
    return radiatingSurface::solveRadiatingSurfaceTemperature(temperatureKelvin,
        0.5 * thicknessMeters / properties.conductivityWattsPerMeterKelvin, properties.material.emissivity);
}

[[nodiscard]] inline std::optional<double> readRadiatingBoundaryKelvin(
    const ConductiveLayer& topLayer, const ConductiveColumnProperties& properties) noexcept {
    return readRadiatingBoundaryKelvin(layerTemperatureKelvin(topLayer, properties), layerThicknessMeters(topLayer, properties), properties);
}

} // namespace derivean::simulation::conductiveLayerColumn
