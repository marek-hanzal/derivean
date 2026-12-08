#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::mixtureCooling {

std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(
    std::span<const MixtureConstituent> constituents,
    double referenceTemperatureKelvin,
    double enthalpyJoules
) noexcept {
    if (!std::isfinite(enthalpyJoules) || enthalpyJoules < 0.0 || !std::isfinite(referenceTemperatureKelvin) ||
        referenceTemperatureKelvin < 0.0 || constituents.empty()) {
        return std::nullopt;
    }
    double liquidHeatCapacity = 0.0;
    for (const auto& constituent : constituents) {
        const auto& material = constituent.enthalpy;
        if (!std::isfinite(constituent.massKilograms) || constituent.massKilograms < 0.0 ||
            !std::isfinite(material.solidSpecificHeatJoulesPerKilogramKelvin) || material.solidSpecificHeatJoulesPerKilogramKelvin <= 0.0 ||
            !std::isfinite(material.liquidSpecificHeatJoulesPerKilogramKelvin) || material.liquidSpecificHeatJoulesPerKilogramKelvin <= 0.0 ||
            !(referenceTemperatureKelvin <= material.fusion.solidusKelvin && material.fusion.solidusKelvin <= material.fusion.liquidusKelvin) ||
            !std::isfinite(material.fusion.liquidusKelvin) || !std::isfinite(material.fusion.fusionEnthalpyJoulesPerKilogram) ||
            material.fusion.fusionEnthalpyJoulesPerKilogram < 0.0) {
            return std::nullopt;
        }
        double lowerTemperature = 0.0;
        for (const auto& band : material.lowerSolidHeatCapacityBands) {
            if (!(band.upperTemperatureKelvin > lowerTemperature && band.upperTemperatureKelvin <= material.fusion.solidusKelvin) ||
                !std::isfinite(band.specificHeatJoulesPerKilogramKelvin) || band.specificHeatJoulesPerKilogramKelvin <= 0.0) {
                return std::nullopt;
            }
            lowerTemperature = band.upperTemperatureKelvin;
        }
        liquidHeatCapacity += constituent.massKilograms * material.liquidSpecificHeatJoulesPerKilogramKelvin;
    }
    if (liquidHeatCapacity <= 0.0 || !std::isfinite(liquidHeatCapacity)) {
        return std::nullopt;
    }

    double lowerKelvin = referenceTemperatureKelvin;
    double upperKelvin = std::numeric_limits<double>::infinity();
    double lowerEnthalpy = 0.0;
    double upperEnthalpy = std::numeric_limits<double>::infinity();
    const auto visitThreshold = [&](double threshold) -> std::optional<MixtureEquilibrium> {
        if (threshold < referenceTemperatureKelvin) {
            return std::nullopt;
        }
        const double solidSide = computeMixtureEnthalpyJoules(constituents, {threshold, 0.0}, referenceTemperatureKelvin);
        const double liquidSide = computeMixtureEnthalpyJoules(constituents, {threshold, 1.0}, referenceTemperatureKelvin);
        if (liquidSide > solidSide && enthalpyJoules >= solidSide && enthalpyJoules <= liquidSide) {
            // Constituents with the same isothermal transition share the plateau progress.
            return MixtureEquilibrium{threshold, (enthalpyJoules - solidSide) / (liquidSide - solidSide)};
        }
        if (liquidSide <= enthalpyJoules && threshold >= lowerKelvin) {
            lowerKelvin = threshold;
            lowerEnthalpy = liquidSide;
        }
        if (solidSide > enthalpyJoules && threshold <= upperKelvin) {
            upperKelvin = threshold;
            upperEnthalpy = solidSide;
        }
        return std::nullopt;
    };
    // Heat-capacity bands and phase thresholds bound the affine enthalpy intervals.
    for (const auto& constituent : constituents) {
        const auto& material = constituent.enthalpy;
        for (const auto& band : material.lowerSolidHeatCapacityBands) {
            if (const auto plateau = visitThreshold(band.upperTemperatureKelvin)) {
                return plateau;
            }
        }
        if (const auto plateau = visitThreshold(material.fusion.solidusKelvin)) {
            return plateau;
        }
        if (material.fusion.liquidusKelvin > material.fusion.solidusKelvin) {
            if (const auto plateau = visitThreshold(material.fusion.liquidusKelvin)) {
                return plateau;
            }
        }
    }
    if (!std::isfinite(upperKelvin)) {
        const double temperatureKelvin = lowerKelvin + (enthalpyJoules - lowerEnthalpy) / liquidHeatCapacity;
        return std::isfinite(temperatureKelvin) ? std::optional{MixtureEquilibrium{temperatureKelvin, 1.0, 1.0 / liquidHeatCapacity}} : std::nullopt;
    }
    const double progress = (enthalpyJoules - lowerEnthalpy) / (upperEnthalpy - lowerEnthalpy);
    const double temperature = std::lerp(lowerKelvin, upperKelvin, progress);
    return MixtureEquilibrium{temperature, temperature == lowerKelvin ? 1.0 : 0.0,
        (upperKelvin - lowerKelvin) / (upperEnthalpy - lowerEnthalpy)};
}

} // namespace derivean::simulation::mixtureCooling
