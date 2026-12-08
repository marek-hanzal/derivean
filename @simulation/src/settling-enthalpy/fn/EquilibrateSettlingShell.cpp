#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

namespace derivean::simulation::settlingEnthalpy {

std::array<mixtureCooling::MixtureConstituent, 2> shellConstituents(
    const CoupledSettlingConfiguration& configuration, double dispersedVolumeFraction, double shellVolumeCubicMeters
) noexcept {
    const auto& material = configuration.sphere.material;
    return {{
        {shellVolumeCubicMeters * dispersedVolumeFraction * material.dispersedDensityKilogramsPerCubicMeter,
            configuration.dispersedEnthalpy},
        {shellVolumeCubicMeters * (1.0 - dispersedVolumeFraction) * material.carrierDensityKilogramsPerCubicMeter,
            configuration.carrierEnthalpy},
    }};
}

std::optional<SettlingThermalShell> equilibrateSettlingShell(
    const CoupledSettlingConfiguration& configuration, double shellVolumeCubicMeters, double dispersedVolumeFraction,
    double thermalEnthalpyJoules, double depositedHeatJoules
) noexcept {
    if (!(dispersedVolumeFraction >= 0.0 && dispersedVolumeFraction <= 1.0)) {
        return std::nullopt;
    }
    const auto constituents = shellConstituents(configuration, dispersedVolumeFraction, shellVolumeCubicMeters);
    const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(
        constituents, configuration.referenceTemperatureKelvin, thermalEnthalpyJoules);
    if (!equilibrium) {
        return std::nullopt;
    }
    return SettlingThermalShell{dispersedVolumeFraction, thermalEnthalpyJoules, depositedHeatJoules, *equilibrium};
}

} // namespace derivean::simulation::settlingEnthalpy
