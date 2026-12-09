#include "layered-skin-thermoelasticity/fn/ReadLayeredSkinThermoelasticSection.hpp"

#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <vector>

namespace derivean::simulation::layeredSkinThermoelasticity {

thermoelasticRestraint::ThermoelasticSection readLayeredSkinThermoelasticSection(
    std::span<const conductiveLayerColumn::ConductiveLayer> layers,
    const conductiveLayerColumn::ConductiveColumnProperties& properties,
    double surfaceTemperatureKelvin, double expansionPerKelvin, double youngModulusPascals) {
    using namespace conductiveLayerColumn;
    const double thicknessMeters = layeredCoolingChannel::readSolidSkinMeters(layers, properties, surfaceTemperatureKelvin);
    if (!(thicknessMeters > 0.0)) return {};

    const double solidusKelvin = properties.material.phase.solidusKelvin;
    const auto strainAtTemperature = [expansionPerKelvin, solidusKelvin](double temperatureKelvin) {
        return expansionPerKelvin * (temperatureKelvin - solidusKelvin);
    };
    std::vector<thermoelasticStrip::ThermalStrainSample> samples{{0.0, strainAtTemperature(surfaceTemperatureKelvin)}};
    double depthMeters = 0.0;
    double bottomTemperature = solidusKelvin;
    for (const auto& layer : layers) {
        const double layerThickness = layerThicknessMeters(layer, properties);
        const double centerMeters = depthMeters + 0.5 * layerThickness;
        if (centerMeters >= thicknessMeters) {
            bottomTemperature = solidusKelvin;
            break;
        }
        bottomTemperature = layerTemperatureKelvin(layer, properties);
        samples.push_back({centerMeters, strainAtTemperature(bottomTemperature)});
        depthMeters += layerThickness;
    }
    // At the solidus crossing the strain is zero. A fully solid column extends the last temperature to its insulated bottom.
    samples.push_back({thicknessMeters, strainAtTemperature(bottomTemperature)});
    const auto response = thermoelasticStrip::evaluateThermoelasticStrip(samples, youngModulusPascals);
    return {thicknessMeters, response.freeMeanStrain, response.freePeakTensionPascals};
}

} // namespace derivean::simulation::layeredSkinThermoelasticity
