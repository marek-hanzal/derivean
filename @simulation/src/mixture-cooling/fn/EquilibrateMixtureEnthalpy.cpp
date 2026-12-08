#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"

#include <array>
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
    double solidHeatCapacity = 0.0;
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
        solidHeatCapacity += constituent.massKilograms * material.solidSpecificHeatJoulesPerKilogramKelvin;
        liquidHeatCapacity += constituent.massKilograms * material.liquidSpecificHeatJoulesPerKilogramKelvin;
    }
    if (liquidHeatCapacity <= 0.0 || !std::isfinite(liquidHeatCapacity) || !std::isfinite(solidHeatCapacity)) {
        return std::nullopt;
    }
    if (enthalpyJoules == 0.0) {
        return MixtureEquilibrium{referenceTemperatureKelvin, 0.0, 1.0 / solidHeatCapacity};
    }

    double lowerKelvin = referenceTemperatureKelvin;
    double upperKelvin = std::numeric_limits<double>::infinity();
    double lowerEnthalpy = 0.0;
    double upperEnthalpy = std::numeric_limits<double>::infinity();
    // The total enthalpy is affine between thresholds and may jump at isothermal fusion.
    for (const auto& constituent : constituents) {
        const auto& fusion = constituent.enthalpy.fusion;
        for (double threshold : std::array{fusion.solidusKelvin, fusion.liquidusKelvin}) {
            const double solidSide = computeMixtureEnthalpyJoules(constituents, {threshold, 0.0}, referenceTemperatureKelvin);
            const double liquidSide = computeMixtureEnthalpyJoules(constituents, {threshold, 1.0}, referenceTemperatureKelvin);
            if (liquidSide > solidSide && enthalpyJoules >= solidSide && enthalpyJoules <= liquidSide) {
                // Constituents with the same isothermal transition share the plateau progress.
                const double meltFraction = (enthalpyJoules - solidSide) / (liquidSide - solidSide);
                return MixtureEquilibrium{threshold, meltFraction};
            }
            if (liquidSide <= enthalpyJoules && threshold >= lowerKelvin) {
                lowerKelvin = threshold;
                lowerEnthalpy = liquidSide;
            }
            if (solidSide > enthalpyJoules && threshold <= upperKelvin) {
                upperKelvin = threshold;
                upperEnthalpy = solidSide;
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
