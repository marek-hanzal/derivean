#include "conductive-layer-column/fn/AdvanceConductiveLayerColumn.hpp"

#include "conductive-layer-column/fn/ReadConductiveLayer.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>

namespace derivean::simulation::conductiveLayerColumn {

std::optional<double> advanceConductiveLayerColumn(
    std::span<ConductiveLayer> layers, const ConductiveColumnProperties& properties, double stepSeconds) noexcept {
    const auto& material = properties.material;
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (layers.empty() || !(stepSeconds >= 0.0 && std::isfinite(stepSeconds)) ||
        !positiveFinite(properties.conductivityWattsPerMeterKelvin) || !positiveFinite(properties.densityKilogramsPerCubicMeter) ||
        !positiveFinite(properties.areaSquareMeters) || !positiveFinite(material.specificHeatCapacityJoulesPerKilogramKelvin) ||
        !(material.emissivity >= 0.0 && material.emissivity <= 1.0) ||
        !positiveFinite(material.phase.solidusKelvin) || !positiveFinite(material.phase.liquidusKelvin) ||
        material.phase.liquidusKelvin <= material.phase.solidusKelvin ||
        !(material.phase.fusionEnthalpyJoulesPerKilogram >= 0.0 && std::isfinite(material.phase.fusionEnthalpyJoulesPerKilogram))) {
        return std::nullopt;
    }
    const auto boundary = readRadiatingBoundaryKelvin(layers.front(), properties);
    if (!boundary) return std::nullopt;
    const double area = properties.areaSquareMeters;
    const double radiatedWatts = area * material::computeRadiativeHeatFluxWattsPerSquareMeter(material.emissivity, *boundary, 0.0);
    double temperature = layerTemperatureKelvin(layers.front(), properties);
    double thickness = layerThicknessMeters(layers.front(), properties);
    double incomingWatts = -radiatedWatts;
    // The true boundary derivative includes the series thermal resistance. Its radiation-only
    // value bounds the contribution to the explicit diffusion limit.
    double upperConductance = 4.0 * area * material.emissivity *
        simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        temperature * temperature * temperature;
    for (std::size_t layer = 0; layer < layers.size(); ++layer) {
        const double capacity = layers[layer].massKilograms * material.specificHeatCapacityJoulesPerKilogramKelvin;
        if (!positiveFinite(capacity) || !positiveFinite(thickness) || !(temperature >= 0.0 && std::isfinite(temperature))) {
            return std::nullopt;
        }
        double lowerConductance = 0.0;
        double lowerTemperature = temperature;
        double lowerThickness = thickness;
        if (layer + 1 < layers.size()) {
            lowerTemperature = layerTemperatureKelvin(layers[layer + 1], properties);
            lowerThickness = layerThicknessMeters(layers[layer + 1], properties);
            lowerConductance = 2.0 * properties.conductivityWattsPerMeterKelvin * area / (thickness + lowerThickness);
        }
        if (!((upperConductance + lowerConductance) * stepSeconds <= capacity)) return std::nullopt;
        const double outgoingWatts = lowerConductance * (temperature - lowerTemperature);
        layers[layer].enthalpyJoules += (incomingWatts - outgoingWatts) * stepSeconds;
        if (!std::isfinite(layers[layer].enthalpyJoules)) return std::nullopt;
        incomingWatts = outgoingWatts;
        upperConductance = lowerConductance;
        temperature = lowerTemperature;
        thickness = lowerThickness;
    }
    return radiatedWatts * stepSeconds;
}

} // namespace derivean::simulation::conductiveLayerColumn
