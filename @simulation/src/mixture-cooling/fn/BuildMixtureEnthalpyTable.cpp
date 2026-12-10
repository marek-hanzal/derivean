#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::mixtureCooling {

std::optional<MixtureEnthalpyTable> buildMixtureEnthalpyTable(
    std::span<const materialEnthalpy::MaterialEnthalpyProperties> materials, double referenceTemperatureKelvin) {
    if (materials.empty() || !std::isfinite(referenceTemperatureKelvin) || referenceTemperatureKelvin < 0.0) {
        return std::nullopt;
    }

    MixtureEnthalpyTable table{.referenceTemperatureKelvin = referenceTemperatureKelvin};
    table.liquidSpecificHeats.reserve(materials.size());
    std::vector<double> temperatures;
    for (const auto& material : materials) {
        if (!std::isfinite(material.solidSpecificHeatJoulesPerKilogramKelvin) ||
            material.solidSpecificHeatJoulesPerKilogramKelvin <= 0.0 ||
            !std::isfinite(material.liquidSpecificHeatJoulesPerKilogramKelvin) ||
            material.liquidSpecificHeatJoulesPerKilogramKelvin <= 0.0 ||
            !(referenceTemperatureKelvin <= material.fusion.solidusKelvin &&
              material.fusion.solidusKelvin <= material.fusion.liquidusKelvin) ||
            !std::isfinite(material.fusion.liquidusKelvin) ||
            !std::isfinite(material.fusion.fusionEnthalpyJoulesPerKilogram) ||
            material.fusion.fusionEnthalpyJoulesPerKilogram < 0.0) {
            return std::nullopt;
        }
        double lowerTemperature = 0.0;
        for (const auto& band : material.lowerSolidHeatCapacityBands) {
            if (!(band.upperTemperatureKelvin > lowerTemperature &&
                  band.upperTemperatureKelvin <= material.fusion.solidusKelvin) ||
                !std::isfinite(band.specificHeatJoulesPerKilogramKelvin) ||
                band.specificHeatJoulesPerKilogramKelvin <= 0.0) {
                return std::nullopt;
            }
            lowerTemperature = band.upperTemperatureKelvin;
            if (lowerTemperature >= referenceTemperatureKelvin) {
                temperatures.push_back(lowerTemperature);
            }
        }
        temperatures.push_back(material.fusion.solidusKelvin);
        temperatures.push_back(material.fusion.liquidusKelvin);
        table.liquidSpecificHeats.push_back(material.liquidSpecificHeatJoulesPerKilogramKelvin);
    }
    std::ranges::sort(temperatures);
    temperatures.erase(std::ranges::unique(temperatures).begin(), temperatures.end());
    table.knots.reserve(temperatures.size());
    for (const double temperature : temperatures) {
        MixtureEnthalpyKnot knot{.temperatureKelvin = temperature};
        knot.constituents.reserve(materials.size());
        for (const auto& material : materials) {
            const SpecificEnthalpyLimits limits{
                computeConstituentSpecificEnthalpyJoulesPerKilogram(material, {temperature, 0.0},
                                                                    referenceTemperatureKelvin),
                computeConstituentSpecificEnthalpyJoulesPerKilogram(material, {temperature, 1.0},
                                                                    referenceTemperatureKelvin),
            };
            if (!std::isfinite(limits.solidSideJoulesPerKilogram) ||
                !std::isfinite(limits.liquidSideJoulesPerKilogram)) {
                return std::nullopt;
            }
            knot.constituents.push_back(limits);
        }
        table.knots.push_back(std::move(knot));
    }
    return table;
}

} // namespace derivean::simulation::mixtureCooling
