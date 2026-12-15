#include "radial-mechanics/fn/EvaluateSettlingInterface.hpp"

#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineSpeciesCapacity = 16U;

[[nodiscard]] double evaluateSpeciesEnergy(const thermodynamics::MaterialEquationOfState& equation,
                                           double pressurePascals, double temperatureKelvin) noexcept {
    const double solidusKelvin = thermodynamics::solidusTemperatureKelvin(equation, pressurePascals);
    const double liquidusKelvin = thermodynamics::liquidusTemperatureKelvin(equation, pressurePascals);
    const double liquidFraction = thermodynamics::liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
    return thermodynamics::specificInternalEnergyJoulesPerKilogram(equation, temperatureKelvin, liquidFraction);
}

[[nodiscard]] double evaluateSpeciesDensity(const thermodynamics::MaterialEquationOfState& equation,
                                            double pressurePascals, double temperatureKelvin) noexcept {
    const double solidusKelvin = thermodynamics::solidusTemperatureKelvin(equation, pressurePascals);
    const double liquidusKelvin = thermodynamics::liquidusTemperatureKelvin(equation, pressurePascals);
    const double liquidFraction = thermodynamics::liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
    return thermodynamics::densityKilogramsPerCubicMeter(equation, pressurePascals, temperatureKelvin, liquidFraction);
}

} // namespace

RadialInterfaceExchange evaluateRadialInterfaceExchange(const RadialInterfaceInputs& inputs,
                                                        std::span<double> deltaMassIntoInnerKilograms) {
    const std::size_t speciesCount = inputs.speciesEquations.size();
    std::fill(deltaMassIntoInnerKilograms.begin(), deltaMassIntoInnerKilograms.end(), 0.0);
    if (speciesCount < 2U || !(inputs.interfaceGravityMetersPerSecondSquared > 0.0) ||
        !(inputs.interfaceAreaSquareMeters > 0.0) || !(inputs.radialLeverArmMeters > 0.0) ||
        !(inputs.substepDurationSeconds > 0.0)) {
        return {};
    }

    // Series viscous drag across the two adjoining half-cells guarantees that frozen solid layers
    // trap dense inclusions even when adjoining an interior molten layer (#480).
    if (!(inputs.innerViscosityPascalSeconds > 0.0) || !(inputs.outerViscosityPascalSeconds > 0.0)) {
        return {};
    }
    const double totalThickness = inputs.innerThicknessMeters + inputs.outerThicknessMeters;
    const double interfaceViscosity =
        totalThickness > 0.0 ? (inputs.innerThicknessMeters * inputs.innerViscosityPascalSeconds +
                                inputs.outerThicknessMeters * inputs.outerViscosityPascalSeconds) /
                                   totalThickness
                             : 0.5 * (inputs.innerViscosityPascalSeconds + inputs.outerViscosityPascalSeconds);
    if (!std::isfinite(interfaceViscosity) || !(interfaceViscosity > 0.0)) {
        return {};
    }

    const double interfacePressure = std::max(0.0, 0.5 * (inputs.innerPressurePascals + inputs.outerPressurePascals));
    const double interfaceTemperature =
        std::max(1.0, 0.5 * (inputs.innerTemperatureKelvin + inputs.outerTemperatureKelvin));

    std::array<double, inlineSpeciesCapacity> inlineDensities{};
    std::array<double, inlineSpeciesCapacity> inlineInnerVolumes{};
    std::array<double, inlineSpeciesCapacity> inlineOuterVolumes{};
    std::array<double, inlineSpeciesCapacity> inlineDesiredInward{};
    std::array<double, inlineSpeciesCapacity> inlineDesiredOutward{};
    std::vector<double> overflowBuffer;

    std::span<double> densities;
    std::span<double> innerVolumes;
    std::span<double> outerVolumes;
    std::span<double> desiredInward;
    std::span<double> desiredOutward;
    if (speciesCount <= inlineSpeciesCapacity) {
        densities = std::span{inlineDensities.data(), speciesCount};
        innerVolumes = std::span{inlineInnerVolumes.data(), speciesCount};
        outerVolumes = std::span{inlineOuterVolumes.data(), speciesCount};
        desiredInward = std::span{inlineDesiredInward.data(), speciesCount};
        desiredOutward = std::span{inlineDesiredOutward.data(), speciesCount};
    } else {
        overflowBuffer.assign(speciesCount * 5U, 0.0);
        densities = std::span{overflowBuffer.data(), speciesCount};
        innerVolumes = std::span{overflowBuffer.data() + speciesCount, speciesCount};
        outerVolumes = std::span{overflowBuffer.data() + speciesCount * 2U, speciesCount};
        desiredInward = std::span{overflowBuffer.data() + speciesCount * 3U, speciesCount};
        desiredOutward = std::span{overflowBuffer.data() + speciesCount * 4U, speciesCount};
    }

    double totalInnerVolume = 0.0;
    double totalOuterVolume = 0.0;
    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const auto* equation = inputs.speciesEquations[index];
        if (equation == nullptr) {
            return {};
        }
        const double density = evaluateSpeciesDensity(*equation, interfacePressure, interfaceTemperature);
        if (!(density > 0.0) || !std::isfinite(density)) {
            return {};
        }
        densities[index] = density;
        innerVolumes[index] = std::max(0.0, inputs.innerSpeciesMassesKilograms[index]) / density;
        outerVolumes[index] = std::max(0.0, inputs.outerSpeciesMassesKilograms[index]) / density;
        totalInnerVolume += innerVolumes[index];
        totalOuterVolume += outerVolumes[index];
    }
    if (!(totalInnerVolume > 0.0) || !(totalOuterVolume > 0.0)) {
        return {};
    }

    double interfaceMeanDensity = 0.0;
    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const double meanVolumeFraction =
            0.5 * (innerVolumes[index] / totalInnerVolume + outerVolumes[index] / totalOuterVolume);
        interfaceMeanDensity += meanVolumeFraction * densities[index];
    }

    const double stokesPrefactor = inputs.interfaceGravityMetersPerSecondSquared / (18.0 * interfaceViscosity);
    double totalDesiredInwardVolume = 0.0;
    double totalDesiredOutwardVolume = 0.0;
    double totalRawInwardVolumeRate = 0.0;
    double totalRawOutwardVolumeRate = 0.0;
    double totalAvailableInwardVolume = 0.0;
    double totalAvailableOutwardVolume = 0.0;

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const double diameter = inputs.speciesEquations[index]->characteristicDropletDiameterMeters;
        if (!(diameter > 0.0)) {
            continue;
        }
        const double densityContrast = densities[index] - interfaceMeanDensity;
        const double squaredDiameter = diameter * diameter;
        if (densityContrast > 0.0 && outerVolumes[index] > 0.0) {
            const double settlingVelocity = stokesPrefactor * densityContrast * squaredDiameter;
            const double drainageRate = (inputs.interfaceAreaSquareMeters * settlingVelocity) / totalOuterVolume;
            totalRawInwardVolumeRate += outerVolumes[index] * drainageRate;
            totalAvailableInwardVolume += outerVolumes[index];
            const double exponentArgument = drainageRate * inputs.substepDurationSeconds;
            const double exchangeFraction = std::min(inputs.maximumFractionPerSubstep, -std::expm1(-exponentArgument));
            desiredInward[index] = outerVolumes[index] * exchangeFraction;
            totalDesiredInwardVolume += desiredInward[index];
        } else if (densityContrast < 0.0 && innerVolumes[index] > 0.0) {
            const double risingVelocity = stokesPrefactor * (-densityContrast) * squaredDiameter;
            const double riseRate = (inputs.interfaceAreaSquareMeters * risingVelocity) / totalInnerVolume;
            totalRawOutwardVolumeRate += innerVolumes[index] * riseRate;
            totalAvailableOutwardVolume += innerVolumes[index];
            const double exponentArgument = riseRate * inputs.substepDurationSeconds;
            const double exchangeFraction = std::min(inputs.maximumFractionPerSubstep, -std::expm1(-exponentArgument));
            desiredOutward[index] = innerVolumes[index] * exchangeFraction;
            totalDesiredOutwardVolume += desiredOutward[index];
        }
    }

    const double referenceVolume = std::min(totalInnerVolume, totalOuterVolume);
    double effectiveTurnoverRate =
        referenceVolume > 0.0 ? (std::min(totalRawInwardVolumeRate, totalRawOutwardVolumeRate) / referenceVolume) : 0.0;
    const double exchangeableFraction =
        referenceVolume > 0.0 ? (std::min(totalAvailableInwardVolume, totalAvailableOutwardVolume) / referenceVolume)
                              : 0.0;
    // Once an interface is >99.5% differentiated, cap the substep probe rate to its remaining
    // exchangeable fraction so steady-state steps complete cleanly in one substep.
    constexpr double saturatedInterfaceFraction = 5.0e-3;
    if (exchangeableFraction < saturatedInterfaceFraction && inputs.substepDurationSeconds > 0.0) {
        effectiveTurnoverRate = std::min(effectiveTurnoverRate, exchangeableFraction / inputs.substepDurationSeconds);
    }

    const double exchangedVolume = std::min(totalDesiredInwardVolume, totalDesiredOutwardVolume);
    if (!(exchangedVolume > 0.0)) {
        return {.maximumDrainageRatePerSecond = effectiveTurnoverRate};
    }

    const double inwardScale = exchangedVolume / totalDesiredInwardVolume;
    const double outwardScale = exchangedVolume / totalDesiredOutwardVolume;
    const double innerPressure = std::max(0.0, inputs.innerPressurePascals);
    const double outerPressure = std::max(0.0, inputs.outerPressurePascals);
    const double innerTemperature = std::max(0.0, inputs.innerTemperatureKelvin);
    const double outerTemperature = std::max(0.0, inputs.outerTemperatureKelvin);

    double totalInwardMass = 0.0;
    double totalOutwardMass = 0.0;
    double advectedEnergyIntoInner = 0.0;

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const auto& equation = *inputs.speciesEquations[index];
        if (desiredInward[index] > 0.0) {
            const double maximumAllowedMass =
                inputs.maximumFractionPerSubstep * inputs.outerSpeciesMassesKilograms[index];
            const double movedMass =
                std::min(densities[index] * desiredInward[index] * inwardScale, maximumAllowedMass);
            const double specificEnergy = evaluateSpeciesEnergy(equation, outerPressure, outerTemperature);
            deltaMassIntoInnerKilograms[index] = movedMass;
            advectedEnergyIntoInner += movedMass * specificEnergy;
            totalInwardMass += movedMass;
        } else if (desiredOutward[index] > 0.0) {
            const double maximumAllowedMass =
                inputs.maximumFractionPerSubstep * inputs.innerSpeciesMassesKilograms[index];
            const double movedMass =
                std::min(densities[index] * desiredOutward[index] * outwardScale, maximumAllowedMass);
            const double specificEnergy = evaluateSpeciesEnergy(equation, innerPressure, innerTemperature);
            deltaMassIntoInnerKilograms[index] = -movedMass;
            advectedEnergyIntoInner -= movedMass * specificEnergy;
            totalOutwardMass += movedMass;
        }
    }

    const double netDownwardMass = totalInwardMass - totalOutwardMass;
    const double gravitationalHeating =
        std::max(0.0, inputs.interfaceGravityMetersPerSecondSquared * inputs.radialLeverArmMeters * netDownwardMass);

    return RadialInterfaceExchange{
        .advectedEnergyIntoInnerJoules = advectedEnergyIntoInner,
        .gravitationalHeatingJoules = gravitationalHeating,
        .settledDenseMassKilograms = totalInwardMass,
        .maximumDrainageRatePerSecond = effectiveTurnoverRate,
    };
}

} // namespace derivean::simulation::radialMechanics
