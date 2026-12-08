#include "settling-interface/fn/EvaluateSettlingInterfaceCooling.hpp"

#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"
#include "phase-mobility/fn/ComputeMobileSettlingFlow.hpp"
#include "phase-mobility/fn/ComputeMobileVolumes.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"
#include "settling-enthalpy/fn/ComputeSettlingTransfer.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"
#include "settling-enthalpy/fn/MeasureSettlingRegion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::settlingInterface {

namespace {

using namespace settlingEnthalpy;

[[nodiscard]] double sphereVolume(double radius) noexcept {
    return (4.0 * std::numbers::pi / 3.0) * radius * radius * radius;
}

[[nodiscard]] double shellVolume(double inner, double outer) noexcept {
    return (4.0 * std::numbers::pi / 3.0) * (outer - inner) * (outer * outer + outer * inner + inner * inner);
}

[[nodiscard]] std::optional<SettlingThermalShell> initializeShell(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    double volume, double temperature
) noexcept {
    const double fraction = configuration.sphere.dispersedVolumeFraction;
    const auto constituents = shellConstituents(configuration, fraction, volume);
    const double enthalpy = mixtureCooling::computeMixtureEnthalpyJoules(
        constituents, {temperature, 1.0}, configuration.referenceTemperatureKelvin);
    return equilibrateSettlingShell(configuration, enthalpyTable, volume, fraction, enthalpy, 0.0);
}

[[nodiscard]] std::optional<mixtureRadialCooling::MixtureCoolingShell> makeCoolingShell(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    const SettlingThermalShell& shell,
    double volume, double area, double midpointDepth, double inwardConductance
) noexcept {
    const auto constituents = shellConstituents(configuration, shell.dispersedVolumeFraction, volume / area);
    const double enthalpy = shell.thermalEnthalpyJoules / area;
    const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(
        enthalpyTable, mixtureCooling::mixtureConstituentMasses(constituents), enthalpy, shell.equilibrium.upperEnthalpyKnotIndex);
    if (!equilibrium) {
        return std::nullopt;
    }
    return mixtureRadialCooling::MixtureCoolingShell{midpointDepth, enthalpy, constituents, inwardConductance, 0.0, *equilibrium};
}

[[nodiscard]] bool applyConductedHeat(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    SettlingThermalShell& shell,
    double volume, double enthalpyChangeJoules
) noexcept {
    const auto cooled = equilibrateSettlingShell(configuration, enthalpyTable, volume, shell.dispersedVolumeFraction,
        shell.thermalEnthalpyJoules + enthalpyChangeJoules, shell.depositedHeatJoules, shell.equilibrium.upperEnthalpyKnotIndex);
    if (!cooled) {
        return false;
    }
    shell = *cooled;
    return true;
}

} // namespace

std::optional<SettlingInterfaceCoolingState> evaluateSettlingInterfaceCooling(
    CoupledSettlingConfiguration configuration, double elapsedSeconds,
    double conductivity, double emissivity, std::uint32_t timeSamplesPerDoubling
) {
    // Use the same enthalpy reference for conduction and transport through every phase.
    configuration.referenceTemperatureKelvin = 0.0;
    const auto& sphere = configuration.sphere;
    const auto& material = sphere.material;
    const double radius = sphere.radiusMeters;
    const double thickness = material.dropletDiameterMeters;
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (!positiveFinite(radius) || !positiveFinite(thickness) || radius - 2.0 * thickness <= 0.0 ||
        radius - thickness >= radius || !positiveFinite(conductivity) || !(elapsedSeconds >= 0.0) ||
        !std::isfinite(elapsedSeconds) || !(emissivity >= 0.0 && emissivity <= 1.0) || timeSamplesPerDoubling == 0U ||
        !positiveFinite(material.dispersedDensityKilogramsPerCubicMeter) ||
        !positiveFinite(material.carrierDensityKilogramsPerCubicMeter) ||
        !positiveFinite(material.carrierDynamicViscosityPascalSeconds)) {
        return std::nullopt;
    }

    const double interfaceRadius = radius - thickness;
    const double lowerRadius = interfaceRadius - thickness;
    const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
    const double innerVolume = shellVolume(lowerRadius, interfaceRadius);
    const double outerVolume = shellVolume(interfaceRadius, radius);
    const double initialDensity = computeMixtureDensity(material, sphere.dispersedVolumeFraction);
    const double fixedInteriorMass = sphereVolume(lowerRadius) * initialDensity;
    const auto enthalpyTable = buildSettlingEnthalpyTable(configuration, configuration.referenceTemperatureKelvin);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    const auto initialInner = initializeShell(configuration, *enthalpyTable, innerVolume, configuration.initialInnerTemperatureKelvin);
    const auto initialOuter = initializeShell(configuration, *enthalpyTable, outerVolume, configuration.initialOuterTemperatureKelvin);
    if (!initialInner || !initialOuter) {
        return std::nullopt;
    }

    auto inner = *initialInner;
    auto outer = *initialOuter;
    const auto measureDensity = [&](const SettlingThermalShell& shell) {
        return computeMixtureDensity(material, shell.dispersedVolumeFraction);
    };
    const auto enclosedAtInterface = [&] { return fixedInteriorMass + measureDensity(inner) * innerVolume; };
    const auto bindingEnergy = [&] {
        return gravity::computeShellGravitationalEnergyJoules(lowerRadius, interfaceRadius, measureDensity(inner), fixedInteriorMass) +
            gravity::computeShellGravitationalEnergyJoules(interfaceRadius, radius, measureDensity(outer), enclosedAtInterface());
    };
    const auto mobileVolumes = [&](const SettlingThermalShell& shell) {
        return phaseMobility::computeMobileVolumes(shell.dispersedVolumeFraction, shell.equilibrium,
            configuration.dispersedEnthalpy, configuration.carrierEnthalpy);
    };
    const double initialGravity = bindingEnergy();
    const double interfaceRadiusRatio = interfaceRadius / radius;
    const double inwardConductance = conductivity * interfaceRadiusRatio * interfaceRadiusRatio / thickness;
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(0.5 * thickness, radius, conductivity);
    const double sensibleCapacity = sphere.dispersedVolumeFraction * material.dispersedDensityKilogramsPerCubicMeter *
        configuration.dispersedEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin +
        (1.0 - sphere.dispersedVolumeFraction) * material.carrierDensityKilogramsPerCubicMeter *
        configuration.carrierEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin;
    const double growth = std::exp2(1.0 / timeSamplesPerDoubling) - 1.0;
    const double firstStep = growth * sensibleCapacity * thickness * thickness / conductivity;

    double outwardTemperature = outer.equilibrium.temperatureKelvin;
    double inwardDispersedVolume = 0.0;
    double emitted = 0.0;
    double currentSeconds = 0.0;
    while (currentSeconds < elapsedSeconds) {
        const auto outerMobile = mobileVolumes(outer);
        const auto innerMobile = mobileVolumes(inner);
        const double interfaceMass = enclosedAtInterface();
        const auto flow = phaseMobility::computeMobileSettlingFlow(material, interfaceRadius, interfaceMass,
            outerMobile, innerMobile);
        double step = std::min(elapsedSeconds - currentSeconds, std::max(firstStep, currentSeconds * growth));
        if (flow.inwardRateCubicMetersPerSecond != 0.0) {
            // Refine split transport along with cooling, capped at half the monotone Courant limit.
            step = std::min(step, std::min(0.5, growth) * std::min(innerVolume, outerVolume) / flow.maximumRateCubicMetersPerSecond);
        }
        bool advanced = false;
        while (currentSeconds + step > currentSeconds) {
            const double moved = phaseMobility::limitMobileTransferCubicMeters(
                step * flow.inwardRateCubicMetersPerSecond, outerMobile, innerMobile, outerVolume, innerVolume);
            const SettlingFaceTransfer transfer{.enclosedMassKilograms = interfaceMass, .inwardVolumeCubicMeters = moved,
                .inwardEnthalpyJoules = computeCounterflowEnthalpyJoules(configuration, moved, inner.equilibrium, outer.equilibrium)};
            auto nextInner = applyShellTransfers(configuration, *enthalpyTable, inner, lowerRadius, interfaceRadius, innerVolume,
                {.enclosedMassKilograms = fixedInteriorMass}, transfer);
            auto nextOuter = applyShellTransfers(configuration, *enthalpyTable, outer, interfaceRadius, radius, outerVolume, transfer, {});
            if (!nextInner || !nextOuter) {
                return std::nullopt;
            }
            const auto innerCooling = makeCoolingShell(configuration, *enthalpyTable, *nextInner, innerVolume, surfaceArea, 1.5 * thickness, 0.0);
            const auto outerCooling = makeCoolingShell(configuration, *enthalpyTable, *nextOuter, outerVolume, surfaceArea, 0.5 * thickness, inwardConductance);
            if (!innerCooling || !outerCooling) {
                return std::nullopt;
            }
            std::array cooling{*outerCooling, *innerCooling};
            std::array<mixtureRadialCooling::MixtureCoolingIteration, 2> iteration{};
            const auto surface = mixtureRadialCooling::advanceMixtureRadialCooling(
                *enthalpyTable, cooling, iteration, surfaceResistance, emissivity, step);
            if (!surface) {
                step *= 0.5;
                continue;
            }
            if (!applyConductedHeat(configuration, *enthalpyTable, *nextInner, innerVolume,
                    cooling[1].enthalpyChangeJoulesPerSquareMeter * surfaceArea) ||
                !applyConductedHeat(configuration, *enthalpyTable, *nextOuter, outerVolume,
                    cooling[0].enthalpyChangeJoulesPerSquareMeter * surfaceArea)) {
                return std::nullopt;
            }
            inner = *nextInner;
            outer = *nextOuter;
            outwardTemperature = *surface;
            emitted += step * material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, *surface, 0.0);
            inwardDispersedVolume += moved;
            advanced = true;
            break;
        }
        if (!advanced) {
            return std::nullopt;
        }
        currentSeconds += step;
    }

    const auto innerReading = readSettlingShell(configuration, inner, innerVolume, lowerRadius, interfaceRadius);
    const auto outerReading = readSettlingShell(configuration, outer, outerVolume, interfaceRadius, radius);
    const auto flow = phaseMobility::computeMobileSettlingFlow(material, interfaceRadius, enclosedAtInterface(),
        mobileVolumes(outer), mobileVolumes(inner));
    const double interfaceArea = 4.0 * std::numbers::pi * interfaceRadius * interfaceRadius;
    const double dispersedDensityPerInterfaceArea = material.dispersedDensityKilogramsPerCubicMeter / interfaceArea;
    return SettlingInterfaceCoolingState{innerReading, outerReading, outwardTemperature,
        flow.inwardRateCubicMetersPerSecond * dispersedDensityPerInterfaceArea,
        inwardDispersedVolume * dispersedDensityPerInterfaceArea, emitted,
        (inner.depositedHeatJoules + outer.depositedHeatJoules) / surfaceArea,
        ((inner.thermalEnthalpyJoules - initialInner->thermalEnthalpyJoules) +
        (outer.thermalEnthalpyJoules - initialOuter->thermalEnthalpyJoules)) / surfaceArea,
        (bindingEnergy() - initialGravity) / surfaceArea,
        (innerReading.dispersedMassKilograms + outerReading.dispersedMassKilograms) / surfaceArea,
        (innerReading.carrierMassKilograms + outerReading.carrierMassKilograms) / surfaceArea};
}

} // namespace derivean::simulation::settlingInterface
