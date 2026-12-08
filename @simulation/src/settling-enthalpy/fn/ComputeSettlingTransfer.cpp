#include "settling-enthalpy/fn/ComputeSettlingTransfer.hpp"

#include "gravity/fn/ComputeShellRedistributionWork.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include <cmath>

namespace derivean::simulation::settlingEnthalpy {

double computeMixtureDensity(const dropletSettling::LiquidSettlingProperties& material, double dispersedVolumeFraction) noexcept {
    return std::lerp(material.carrierDensityKilogramsPerCubicMeter,
        material.dispersedDensityKilogramsPerCubicMeter, dispersedVolumeFraction);
}

double computeCounterflowEnthalpyJoules(
    const CoupledSettlingConfiguration& configuration, double inwardVolumeCubicMeters,
    const SettlingThermalShell& inner, const SettlingThermalShell& outer
) noexcept {
    using mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram;
    const auto& material = configuration.sphere.material;
    const auto& dispersedDonor = inwardVolumeCubicMeters > 0.0 ? outer.equilibrium : inner.equilibrium;
    const auto& carrierDonor = inwardVolumeCubicMeters > 0.0 ? inner.equilibrium : outer.equilibrium;
    const double dispersedEnthalpy = computeConstituentSpecificEnthalpyJoulesPerKilogram(
        configuration.dispersedEnthalpy, dispersedDonor, configuration.referenceTemperatureKelvin);
    const double carrierEnthalpy = computeConstituentSpecificEnthalpyJoulesPerKilogram(
        configuration.carrierEnthalpy, carrierDonor, configuration.referenceTemperatureKelvin);
    return inwardVolumeCubicMeters * (material.dispersedDensityKilogramsPerCubicMeter * dispersedEnthalpy -
        material.carrierDensityKilogramsPerCubicMeter * carrierEnthalpy);
}

std::optional<SettlingThermalShell> applyShellTransfers(
    const CoupledSettlingConfiguration& configuration, const SettlingThermalShell& shell,
    double innerRadiusMeters, double outerRadiusMeters, double volumeCubicMeters,
    const SettlingFaceTransfer& inner, const SettlingFaceTransfer& outer
) noexcept {
    const auto& material = configuration.sphere.material;
    const double densityContrast = material.dispersedDensityKilogramsPerCubicMeter - material.carrierDensityKilogramsPerCubicMeter;
    const double fractionChange = (outer.inwardVolumeCubicMeters - inner.inwardVolumeCubicMeters) / volumeCubicMeters;
    const double densityChange = fractionChange * densityContrast;
    const double innerMassChange = inner.inwardVolumeCubicMeters * densityContrast;
    const double oldDensity = computeMixtureDensity(material, shell.dispersedVolumeFraction);
    const double localHeat = gravity::computeShellRedistributionWorkJoules(innerRadiusMeters, outerRadiusMeters,
        oldDensity + densityChange / 2.0, densityChange, inner.enclosedMassKilograms + innerMassChange / 2.0, innerMassChange);
    return equilibrateSettlingShell(configuration, volumeCubicMeters, shell.dispersedVolumeFraction + fractionChange,
        shell.thermalEnthalpyJoules + (outer.inwardEnthalpyJoules - inner.inwardEnthalpyJoules) + localHeat,
        shell.depositedHeatJoules + localHeat);
}

} // namespace derivean::simulation::settlingEnthalpy
