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
    mixtureCooling::MixtureEquilibrium inner, mixtureCooling::MixtureEquilibrium outer
) noexcept {
    const auto& material = configuration.sphere.material;
    const auto& dispersedDonor = inwardVolumeCubicMeters > 0.0 ? outer : inner;
    const auto& carrierDonor = inwardVolumeCubicMeters > 0.0 ? inner : outer;
    const auto transportEnthalpy = [&](const materialEnthalpy::MaterialEnthalpyProperties& constituent,
        mixtureCooling::MixtureEquilibrium donor) {
        // An isothermal transition can store phase progress at fixed temperature. For a melting interval
        // the model stores one bulk composition, so its transported enthalpy follows the same equilibrium curve.
        if (constituent.fusion.solidusKelvin == constituent.fusion.liquidusKelvin) {
            donor.isothermalMeltFraction = 1.0;
        }
        return mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram(
            constituent, donor, configuration.referenceTemperatureKelvin);
    };
    const double dispersedEnthalpy = transportEnthalpy(configuration.dispersedEnthalpy, dispersedDonor);
    const double carrierEnthalpy = transportEnthalpy(configuration.carrierEnthalpy, carrierDonor);
    return inwardVolumeCubicMeters * (material.dispersedDensityKilogramsPerCubicMeter * dispersedEnthalpy -
        material.carrierDensityKilogramsPerCubicMeter * carrierEnthalpy);
}

double computeShellSettlingHeatJoules(
    double densityContrast, double oldDensity, double innerRadiusMeters, double outerRadiusMeters, double volumeCubicMeters,
    const SettlingFaceTransfer& inner, const SettlingFaceTransfer& outer
) noexcept {
    const double densityChange = (outer.inwardVolumeCubicMeters - inner.inwardVolumeCubicMeters) / volumeCubicMeters * densityContrast;
    const double innerMassChange = inner.inwardVolumeCubicMeters * densityContrast;
    return gravity::computeShellRedistributionWorkJoules(innerRadiusMeters, outerRadiusMeters,
        oldDensity + densityChange / 2.0, densityChange, inner.enclosedMassKilograms + innerMassChange / 2.0, innerMassChange);
}

std::optional<SettlingThermalShell> applyShellTransfers(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    const SettlingThermalShell& shell,
    double innerRadiusMeters, double outerRadiusMeters, double volumeCubicMeters,
    const SettlingFaceTransfer& inner, const SettlingFaceTransfer& outer
) noexcept {
    const auto& material = configuration.sphere.material;
    const double densityContrast = material.dispersedDensityKilogramsPerCubicMeter - material.carrierDensityKilogramsPerCubicMeter;
    const double fractionChange = (outer.inwardVolumeCubicMeters - inner.inwardVolumeCubicMeters) / volumeCubicMeters;
    const double oldDensity = computeMixtureDensity(material, shell.dispersedVolumeFraction);
    const double localHeat = computeShellSettlingHeatJoules(
        densityContrast, oldDensity, innerRadiusMeters, outerRadiusMeters, volumeCubicMeters, inner, outer);
    return equilibrateSettlingShell(configuration, enthalpyTable, volumeCubicMeters, shell.dispersedVolumeFraction + fractionChange,
        shell.thermalEnthalpyJoules + (outer.inwardEnthalpyJoules - inner.inwardEnthalpyJoules) + localHeat,
        shell.depositedHeatJoules + localHeat, shell.equilibrium.upperEnthalpyKnotIndex);
}

} // namespace derivean::simulation::settlingEnthalpy
