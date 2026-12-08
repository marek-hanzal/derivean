#include "settling-enthalpy/fn/EvaluateCoupledSettling.hpp"

#include "droplet-settling/fn/ComputeSettlingFlux.hpp"
#include "droplet-settling/fn/ComputeSettlingLaw.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"
#include "gravity/fn/ComputeShellRedistributionWork.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::settlingEnthalpy {

namespace {

using namespace mixtureCooling;

constexpr double sphereAreaScale = 4.0 * std::numbers::pi;
constexpr double sphereVolumeScale = sphereAreaScale / 3.0;

struct ClosedShell {
    double dispersedVolumeFraction;
    double thermalEnthalpyJoules = 0.0;
    double depositedHeatJoules = 0.0;
};

[[nodiscard]] double mixtureDensity(const CoupledSettlingConfiguration& configuration, double dispersedVolumeFraction) noexcept {
    return std::lerp(configuration.sphere.material.carrierDensityKilogramsPerCubicMeter,
        configuration.sphere.material.dispersedDensityKilogramsPerCubicMeter, dispersedVolumeFraction);
}

[[nodiscard]] std::array<MixtureConstituent, 2> shellConstituents(
    const CoupledSettlingConfiguration& configuration, double dispersedVolumeFraction, double shellVolumeCubicMeters
) noexcept {
    return {{
        {shellVolumeCubicMeters * dispersedVolumeFraction * configuration.sphere.material.dispersedDensityKilogramsPerCubicMeter,
            configuration.dispersedEnthalpy},
        {shellVolumeCubicMeters * (1.0 - dispersedVolumeFraction) * configuration.sphere.material.carrierDensityKilogramsPerCubicMeter,
            configuration.carrierEnthalpy},
    }};
}

[[nodiscard]] std::optional<MixtureEquilibrium> equilibrateShell(const ClosedShell& shell,
    const CoupledSettlingConfiguration& configuration, double shellVolumeCubicMeters) noexcept {
    const auto constituents = shellConstituents(configuration, shell.dispersedVolumeFraction, shellVolumeCubicMeters);
    return equilibrateMixtureEnthalpy(constituents, configuration.referenceTemperatureKelvin, shell.thermalEnthalpyJoules);
}

[[nodiscard]] CoupledShellReading makeReading(const ClosedShell& shell, const CoupledSettlingConfiguration& configuration,
    MixtureEquilibrium equilibrium, double shellVolumeCubicMeters, double innerRadiusMeters, double outerRadiusMeters) noexcept {
    const auto constituents = shellConstituents(configuration, shell.dispersedVolumeFraction, shellVolumeCubicMeters);
    return {innerRadiusMeters, outerRadiusMeters, constituents[0].massKilograms, constituents[1].massKilograms,
        equilibrium.temperatureKelvin,
        materialEnthalpy::equilibriumMeltFraction(constituents[0].enthalpy, equilibrium.temperatureKelvin, equilibrium.isothermalMeltFraction),
        materialEnthalpy::equilibriumMeltFraction(constituents[1].enthalpy, equilibrium.temperatureKelvin, equilibrium.isothermalMeltFraction),
        shell.thermalEnthalpyJoules, shell.depositedHeatJoules};
}

[[nodiscard]] bool validConfiguration(const CoupledSettlingConfiguration& configuration, double elapsedSeconds) noexcept {
    const auto& sphere = configuration.sphere;
    const auto positiveFinite = [](double value) { return std::isfinite(value) && value > 0.0; };
    const double liquidus = std::max(configuration.dispersedEnthalpy.fusion.liquidusKelvin,
        configuration.carrierEnthalpy.fusion.liquidusKelvin);
    return sphere.shellCount >= 2U && positiveFinite(sphere.radiusMeters) &&
        sphere.dispersedVolumeFraction >= 0.0 && sphere.dispersedVolumeFraction <= 1.0 &&
        positiveFinite(sphere.material.dispersedDensityKilogramsPerCubicMeter) &&
        positiveFinite(sphere.material.carrierDensityKilogramsPerCubicMeter) &&
        positiveFinite(sphere.material.carrierDynamicViscosityPascalSeconds) && positiveFinite(sphere.material.dropletDiameterMeters) &&
        positiveFinite(configuration.initialInnerTemperatureKelvin) && configuration.initialInnerTemperatureKelvin >= liquidus &&
        positiveFinite(configuration.initialOuterTemperatureKelvin) && configuration.initialOuterTemperatureKelvin >= liquidus &&
        std::isfinite(elapsedSeconds) && elapsedSeconds >= 0.0;
}

} // namespace

std::optional<CoupledSettlingState> evaluateCoupledSettling(
    const CoupledSettlingConfiguration& configuration, double elapsedSeconds
) noexcept {
    if (!validConfiguration(configuration, elapsedSeconds)) {
        return std::nullopt;
    }
    const auto& sphere = configuration.sphere;
    const double radius = sphere.radiusMeters;
    const double shellCount = static_cast<double>(sphere.shellCount);
    const double lowerRadius = radius * std::cbrt((shellCount - 2.0) / shellCount);
    const double interfaceRadius = radius * std::cbrt((shellCount - 1.0) / shellCount);
    const double shellVolume = sphereVolumeScale * radius * radius * radius / shellCount;
    const double area = sphereAreaScale * interfaceRadius * interfaceRadius;
    const double initialDensity = mixtureDensity(configuration, sphere.dispersedVolumeFraction);
    const double interiorMass = (shellCount - 2.0) * shellVolume * initialDensity;
    const double densityContrast = sphere.material.dispersedDensityKilogramsPerCubicMeter -
        sphere.material.carrierDensityKilogramsPerCubicMeter;
    const double referenceTemperature = configuration.referenceTemperatureKelvin;
    ClosedShell inner{sphere.dispersedVolumeFraction};
    ClosedShell outer{sphere.dispersedVolumeFraction};
    const auto initialConstituents = shellConstituents(configuration, sphere.dispersedVolumeFraction, shellVolume);
    if (!equilibrateMixtureEnthalpy(initialConstituents, referenceTemperature, 0.0)) {
        return std::nullopt;
    }
    inner.thermalEnthalpyJoules = computeMixtureEnthalpyJoules(initialConstituents,
        {configuration.initialInnerTemperatureKelvin, 1.0}, referenceTemperature);
    outer.thermalEnthalpyJoules = computeMixtureEnthalpyJoules(initialConstituents,
        {configuration.initialOuterTemperatureKelvin, 1.0}, referenceTemperature);
    const double initialThermalEnthalpy = inner.thermalEnthalpyJoules + outer.thermalEnthalpyJoules;
    const auto gravitationalEnergy = [&] {
        const double innerDensity = mixtureDensity(configuration, inner.dispersedVolumeFraction);
        const double outerDensity = mixtureDensity(configuration, outer.dispersedVolumeFraction);
        return gravity::computeShellGravitationalEnergyJoules(lowerRadius, interfaceRadius, innerDensity, interiorMass) +
            gravity::computeShellGravitationalEnergyJoules(interfaceRadius, radius, outerDensity, interiorMass + innerDensity * shellVolume);
    };
    const double initialGravitationalEnergy = gravitationalEnergy();
    double inwardMetalMass = 0.0;
    double inwardAdvectedEnthalpy = 0.0;
    double currentSeconds = 0.0;
    while (currentSeconds < elapsedSeconds) {
        const double oldInnerDensity = mixtureDensity(configuration, inner.dispersedVolumeFraction);
        const double oldOuterDensity = mixtureDensity(configuration, outer.dispersedVolumeFraction);
        const double enclosedAtInterface = interiorMass + oldInnerDensity * shellVolume;
        const double gravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
            enclosedAtInterface / (interfaceRadius * interfaceRadius);
        const auto settling = dropletSettling::computeSettlingLaw(sphere.material, gravity);
        const double rate = area * dropletSettling::computeInwardSettlingFluxMetersPerSecond(
            outer.dispersedVolumeFraction, inner.dispersedVolumeFraction, settling);
        if (rate == 0.0) {
            break;
        }
        const double maximumVolumeRate = area * std::abs(settling.inwardTerminalSpeedMetersPerSecond);
        const double stepSeconds = std::min(elapsedSeconds - currentSeconds, 0.5 * shellVolume / maximumVolumeRate);
        const double inwardVolume = stepSeconds * rate;
        const double inwardVolumeFraction = inwardVolume / shellVolume;
        const double nextInnerFraction = inner.dispersedVolumeFraction + inwardVolumeFraction;
        const double nextOuterFraction = outer.dispersedVolumeFraction - inwardVolumeFraction;
        if (nextInnerFraction == inner.dispersedVolumeFraction && nextOuterFraction == outer.dispersedVolumeFraction) {
            break;
        }
        if (!(currentSeconds + stepSeconds > currentSeconds) || !(nextInnerFraction >= 0.0 && nextInnerFraction <= 1.0 &&
            nextOuterFraction >= 0.0 && nextOuterFraction <= 1.0)) {
            return std::nullopt;
        }

        const auto innerEquilibrium = equilibrateShell(inner, configuration, shellVolume);
        const auto outerEquilibrium = equilibrateShell(outer, configuration, shellVolume);
        if (!innerEquilibrium || !outerEquilibrium) {
            return std::nullopt;
        }
        const bool dispersedSinks = inwardVolume > 0.0;
        const auto& dispersedDonor = dispersedSinks ? *outerEquilibrium : *innerEquilibrium;
        const auto& carrierDonor = dispersedSinks ? *innerEquilibrium : *outerEquilibrium;
        const double transferredMetalMass = inwardVolume * sphere.material.dispersedDensityKilogramsPerCubicMeter;
        const double counterflowMass = inwardVolume * sphere.material.carrierDensityKilogramsPerCubicMeter;
        const double enthalpyTransfer = transferredMetalMass * computeConstituentSpecificEnthalpyJoulesPerKilogram(
            configuration.dispersedEnthalpy, dispersedDonor, referenceTemperature) -
            counterflowMass * computeConstituentSpecificEnthalpyJoulesPerKilogram(
                configuration.carrierEnthalpy, carrierDonor, referenceTemperature);

        const double densityChange = inwardVolumeFraction * densityContrast;
        const double interfaceMassChange = inwardVolume * densityContrast;
        const double innerWork = gravity::computeShellRedistributionWorkJoules(lowerRadius, interfaceRadius,
            oldInnerDensity + densityChange / 2.0, densityChange, interiorMass, 0.0);
        const double outerWork = gravity::computeShellRedistributionWorkJoules(interfaceRadius, radius,
            oldOuterDensity - densityChange / 2.0, -densityChange, enclosedAtInterface + interfaceMassChange / 2.0,
            interfaceMassChange);
        inner = {nextInnerFraction, inner.thermalEnthalpyJoules + enthalpyTransfer + innerWork, inner.depositedHeatJoules + innerWork};
        outer = {nextOuterFraction, outer.thermalEnthalpyJoules - enthalpyTransfer + outerWork, outer.depositedHeatJoules + outerWork};
        inwardMetalMass += transferredMetalMass;
        inwardAdvectedEnthalpy += enthalpyTransfer;
        currentSeconds += stepSeconds;
    }
    const auto innerEquilibrium = equilibrateShell(inner, configuration, shellVolume);
    const auto outerEquilibrium = equilibrateShell(outer, configuration, shellVolume);
    if (!innerEquilibrium || !outerEquilibrium) {
        return std::nullopt;
    }
    return CoupledSettlingState{
        makeReading(inner, configuration, *innerEquilibrium, shellVolume, lowerRadius, interfaceRadius),
        makeReading(outer, configuration, *outerEquilibrium, shellVolume, interfaceRadius, radius),
        inwardMetalMass, inwardAdvectedEnthalpy, initialThermalEnthalpy, initialGravitationalEnergy, gravitationalEnergy(),
    };
}

} // namespace derivean::simulation::settlingEnthalpy
