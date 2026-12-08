#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"

namespace derivean::simulation::settlingEnthalpy {

std::optional<mixtureCooling::MixtureEnthalpyTable> buildSettlingEnthalpyTable(
    const CoupledSettlingConfiguration& configuration, double referenceTemperatureKelvin
) {
    const std::array materials{configuration.dispersedEnthalpy, configuration.carrierEnthalpy};
    return mixtureCooling::buildMixtureEnthalpyTable(materials, referenceTemperatureKelvin);
}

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
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    double shellVolumeCubicMeters, double dispersedVolumeFraction, double thermalEnthalpyJoules, double depositedHeatJoules,
    std::size_t upperKnotHint
) noexcept {
    if (!(dispersedVolumeFraction >= 0.0 && dispersedVolumeFraction <= 1.0)) {
        return std::nullopt;
    }
    const auto constituents = shellConstituents(configuration, dispersedVolumeFraction, shellVolumeCubicMeters);
    const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(enthalpyTable,
        mixtureCooling::mixtureConstituentMasses(constituents), thermalEnthalpyJoules, upperKnotHint);
    if (!equilibrium) {
        return std::nullopt;
    }
    return SettlingThermalShell{dispersedVolumeFraction, thermalEnthalpyJoules, depositedHeatJoules, *equilibrium};
}

} // namespace derivean::simulation::settlingEnthalpy
