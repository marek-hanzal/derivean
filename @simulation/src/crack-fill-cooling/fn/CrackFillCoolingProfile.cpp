#include "crack-fill-cooling/fn/CrackFillCoolingProfile.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crackFillCooling {

std::optional<CrackFillCoolingProfile> makeCrackFillCoolingProfile(double apertureMeters,
    double wallTemperatureKelvin, const conductiveLayerColumn::ConductiveColumnProperties& properties) noexcept {
    const auto& phase = properties.material.phase;
    const double heatCapacity = properties.material.specificHeatCapacityJoulesPerKilogramKelvin;
    const double density = properties.densityKilogramsPerCubicMeter;
    const double conductivity = properties.conductivityWattsPerMeterKelvin;
    if (!std::isfinite(apertureMeters) || apertureMeters <= 0.0 ||
        !std::isfinite(wallTemperatureKelvin) || wallTemperatureKelvin <= 0.0 ||
        !std::isfinite(heatCapacity) || heatCapacity <= 0.0 || !std::isfinite(density) || density <= 0.0 ||
        !std::isfinite(conductivity) || conductivity <= 0.0 || !std::isfinite(phase.solidusKelvin) ||
        !std::isfinite(phase.liquidusKelvin) || phase.solidusKelvin <= wallTemperatureKelvin ||
        phase.liquidusKelvin <= phase.solidusKelvin || !std::isfinite(phase.fusionEnthalpyJoulesPerKilogram) ||
        phase.fusionEnthalpyJoulesPerKilogram < 0.0) return std::nullopt;

    const double phaseWidthKelvin = phase.liquidusKelvin - phase.solidusKelvin;
    const double solidusAboveWall = phase.solidusKelvin - wallTemperatureKelvin;
    const double mushyHeatCapacity = heatCapacity + phase.fusionEnthalpyJoulesPerKilogram / phaseWidthKelvin;
    const double conductancePerMass = 4.0 * conductivity / (density * apertureMeters * apertureMeters);
    const double liquidusEnthalpy = mushyHeatCapacity * phaseWidthKelvin;
    const double freezeSeconds = mushyHeatCapacity / conductancePerMass * std::log1p(phaseWidthKelvin / solidusAboveWall);
    if (!std::isfinite(conductancePerMass) || conductancePerMass <= 0.0 ||
        !std::isfinite(liquidusEnthalpy) || liquidusEnthalpy <= 0.0 ||
        !std::isfinite(freezeSeconds) || freezeSeconds <= 0.0) return std::nullopt;

    return CrackFillCoolingProfile{solidusAboveWall, phase.liquidusKelvin - wallTemperatureKelvin,
        heatCapacity, mushyHeatCapacity, conductancePerMass, liquidusEnthalpy, freezeSeconds};
}

double crackFillSpecificEnthalpy(const CrackFillCoolingProfile& profile, double ageSeconds) noexcept {
    if (ageSeconds >= profile.freezeSeconds) {
        const double exponent = -(ageSeconds - profile.freezeSeconds) *
            (profile.conductanceWattsPerKilogramKelvin / profile.solidHeatCapacityJoulesPerKilogramKelvin);
        return profile.solidHeatCapacityJoulesPerKilogramKelvin * profile.solidusAboveWallKelvin * std::expm1(exponent);
    }

    const double exponent = -ageSeconds *
        (profile.conductanceWattsPerKilogramKelvin / profile.mushyHeatCapacityJoulesPerKilogramKelvin);
    const double heatLost = profile.mushyHeatCapacityJoulesPerKilogramKelvin *
        profile.liquidusAboveWallKelvin * std::expm1(exponent);
    return std::max(0.0, profile.liquidusEnthalpyJoulesPerKilogram + heatLost);
}

double crackFillLiquidFraction(const CrackFillCoolingProfile& profile, double specificEnthalpyJoulesPerKilogram) noexcept {
    return std::max(0.0, std::min(specificEnthalpyJoulesPerKilogram / profile.liquidusEnthalpyJoulesPerKilogram, 1.0));
}

} // namespace derivean::simulation::crackFillCooling
