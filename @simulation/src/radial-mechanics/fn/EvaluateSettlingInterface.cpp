// Cohesive two-cell radial interface settling law (421 lines): evaluates buoyant species exchange using
// portable Google Highway SIMD exponential batches, volume conservation, and energy advection (docs/credits.md).
#include "radial-mechanics/fn/EvaluateSettlingInterface.hpp"

#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineSpeciesCapacity = 16U;
constexpr double miscibilityTransitionLowerLiquidFraction = 0.40;
constexpr double miscibilityTransitionUpperLiquidFraction = 0.60;

// C^1 cubic Hermite smoothstep across [0.40, 0.60] eliminating any discontinuous miscibility jump at phi == 0.50.
[[nodiscard]] double computeMiscibleLiquidWeight(double liquidFraction) noexcept {
    if (liquidFraction <= miscibilityTransitionLowerLiquidFraction) {
        return 0.0;
    }
    if (liquidFraction >= miscibilityTransitionUpperLiquidFraction) {
        return 1.0;
    }
    const double normalized = (liquidFraction - miscibilityTransitionLowerLiquidFraction) /
                              (miscibilityTransitionUpperLiquidFraction - miscibilityTransitionLowerLiquidFraction);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] double evaluateSpeciesEnergy(const thermodynamics::MaterialEquationOfState& equation,
                                           double pressurePascals, double temperatureKelvin,
                                           const PrecomputedSpeciesPressure* precomputed) noexcept {
    double solidusKelvin = 0.0;
    double liquidusKelvin = 0.0;
    if (precomputed != nullptr) {
        solidusKelvin = precomputed->solidusKelvin;
        liquidusKelvin = precomputed->liquidusKelvin;
    } else {
        const auto bounds = thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
        solidusKelvin = bounds.first;
        liquidusKelvin = bounds.second;
    }
    const double liquidFraction = thermodynamics::liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
    return thermodynamics::specificInternalEnergyJoulesPerKilogram(equation, temperatureKelvin, liquidFraction);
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
    std::array<double, inlineSpeciesCapacity> inlineEffectiveDensities{};
    std::array<double, inlineSpeciesCapacity> inlineLiquidFractions{};
    std::array<double, inlineSpeciesCapacity> inlineInnerVolumes{};
    std::array<double, inlineSpeciesCapacity> inlineOuterVolumes{};
    std::array<double, inlineSpeciesCapacity> inlineDesiredInward{};
    std::array<double, inlineSpeciesCapacity> inlineDesiredOutward{};
    std::vector<double> overflowBuffer;

    std::span<double> densities;
    std::span<double> effectiveDensities;
    std::span<double> liquidFractions;
    std::span<double> innerVolumes;
    std::span<double> outerVolumes;
    std::span<double> desiredInward;
    std::span<double> desiredOutward;
    if (speciesCount <= inlineSpeciesCapacity) {
        densities = std::span{inlineDensities.data(), speciesCount};
        effectiveDensities = std::span{inlineEffectiveDensities.data(), speciesCount};
        liquidFractions = std::span{inlineLiquidFractions.data(), speciesCount};
        innerVolumes = std::span{inlineInnerVolumes.data(), speciesCount};
        outerVolumes = std::span{inlineOuterVolumes.data(), speciesCount};
        desiredInward = std::span{inlineDesiredInward.data(), speciesCount};
        desiredOutward = std::span{inlineDesiredOutward.data(), speciesCount};
    } else {
        overflowBuffer.assign(speciesCount * 7U, 0.0);
        densities = std::span{overflowBuffer.data(), speciesCount};
        effectiveDensities = std::span{overflowBuffer.data() + speciesCount, speciesCount};
        liquidFractions = std::span{overflowBuffer.data() + speciesCount * 2U, speciesCount};
        innerVolumes = std::span{overflowBuffer.data() + speciesCount * 3U, speciesCount};
        outerVolumes = std::span{overflowBuffer.data() + speciesCount * 4U, speciesCount};
        desiredInward = std::span{overflowBuffer.data() + speciesCount * 5U, speciesCount};
        desiredOutward = std::span{overflowBuffer.data() + speciesCount * 6U, speciesCount};
    }

    const bool hasInterfacePressures = inputs.interfaceSpeciesPressures.size() == speciesCount;
    double totalInnerVolume = 0.0;
    double totalOuterVolume = 0.0;
    std::size_t activeSpeciesCount = 0U;
    std::array<std::size_t, inlineSpeciesCapacity> inlineActiveIndices{};
    std::vector<std::size_t> overflowActiveIndices;
    std::size_t* activeIndicesBuffer = inlineActiveIndices.data();
    if (speciesCount > inlineSpeciesCapacity) {
        overflowActiveIndices.resize(speciesCount);
        activeIndicesBuffer = overflowActiveIndices.data();
    }

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const auto* equation = inputs.speciesEquations[index];
        if (equation == nullptr) {
            return {};
        }
        const double innerMass = std::max(0.0, inputs.innerSpeciesMassesKilograms[index]);
        const double outerMass = std::max(0.0, inputs.outerSpeciesMassesKilograms[index]);
        if (!(innerMass > 0.0) && !(outerMass > 0.0)) {
            densities[index] = 0.0;
            effectiveDensities[index] = 0.0;
            liquidFractions[index] = 0.0;
            innerVolumes[index] = 0.0;
            outerVolumes[index] = 0.0;
            continue;
        }
        double solidusKelvin = 0.0;
        double liquidusKelvin = 0.0;
        double coldCompressionFactor = 1.0;
        if (hasInterfacePressures) {
            solidusKelvin = inputs.interfaceSpeciesPressures[index].solidusKelvin;
            liquidusKelvin = inputs.interfaceSpeciesPressures[index].liquidusKelvin;
            coldCompressionFactor = inputs.interfaceSpeciesPressures[index].coldCompressionFactor;
        } else {
            const auto bounds = thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, interfacePressure);
            solidusKelvin = bounds.first;
            liquidusKelvin = bounds.second;
            coldCompressionFactor =
                std::exp(-thermodynamics::compressionLogarithmAtPressure(*equation, interfacePressure));
        }
        const double liquidFraction =
            thermodynamics::liquidMassFraction(interfaceTemperature, solidusKelvin, liquidusKelvin);
        const double density = thermodynamics::densityFromPrecomputedFactorsKilogramsPerCubicMeter(
            *equation, coldCompressionFactor, interfaceTemperature, liquidFraction);
        if (!(density > 0.0) || !std::isfinite(density)) {
            return {};
        }
        liquidFractions[index] = liquidFraction;
        activeIndicesBuffer[activeSpeciesCount++] = index;
        densities[index] = density;
        effectiveDensities[index] = density;
        innerVolumes[index] = innerMass / density;
        outerVolumes[index] = outerMass / density;
        totalInnerVolume += innerVolumes[index];
        totalOuterVolume += outerVolumes[index];
    }
    if (activeSpeciesCount < 2U) {
        return {};
    }
    if (!(totalInnerVolume > 0.0) || !(totalOuterVolume > 0.0)) {
        return {};
    }

    // Miscible liquid species sharing the same conserved chemical family (e.g. molten silicate melts) form one
    // homogeneous liquid phase and do not separate as immiscible droplets from each other, whereas immiscible
    // chemical families (e.g. metallic liquid iron vs silicate magma) and solid crystals retain full buoyancy contrast.
    const double halfInverseInnerVolume = 0.5 / totalInnerVolume;
    const double halfInverseOuterVolume = 0.5 / totalOuterVolume;
    std::array<std::uint32_t, inlineSpeciesCapacity> familyIds{};
    std::array<double, inlineSpeciesCapacity> familyLiquidVolumes{};
    std::array<double, inlineSpeciesCapacity> familyLiquidMasses{};
    std::size_t distinctFamilyCount = 0U;
    std::vector<std::uint32_t> overflowFamilyIds;
    std::vector<double> overflowFamilyVolumes;
    std::vector<double> overflowFamilyMasses;
    std::uint32_t* familyIdsData = familyIds.data();
    double* familyVolumesData = familyLiquidVolumes.data();
    double* familyMassesData = familyLiquidMasses.data();
    if (activeSpeciesCount > inlineSpeciesCapacity) {
        overflowFamilyIds.resize(activeSpeciesCount, 0U);
        overflowFamilyVolumes.resize(activeSpeciesCount, 0.0);
        overflowFamilyMasses.resize(activeSpeciesCount, 0.0);
        familyIdsData = overflowFamilyIds.data();
        familyVolumesData = overflowFamilyVolumes.data();
        familyMassesData = overflowFamilyMasses.data();
    }

    for (std::size_t slot = 0U; slot < activeSpeciesCount; ++slot) {
        const std::size_t index = activeIndicesBuffer[slot];
        const std::uint32_t family = inputs.speciesEquations[index]->conservedChemicalFamily;
        const double miscibleWeight = computeMiscibleLiquidWeight(liquidFractions[index]);
        if (family == 0U || !(miscibleWeight > 0.0)) {
            continue;
        }
        const double meanVolume =
            innerVolumes[index] * halfInverseInnerVolume + outerVolumes[index] * halfInverseOuterVolume;
        const double miscibleVolume = miscibleWeight * meanVolume;
        std::size_t familySlot = distinctFamilyCount;
        for (std::size_t existing = 0U; existing < distinctFamilyCount; ++existing) {
            if (familyIdsData[existing] == family) {
                familySlot = existing;
                break;
            }
        }
        if (familySlot == distinctFamilyCount) {
            familyIdsData[distinctFamilyCount] = family;
            familyVolumesData[distinctFamilyCount] = miscibleVolume;
            familyMassesData[distinctFamilyCount] = miscibleVolume * densities[index];
            ++distinctFamilyCount;
        } else {
            familyVolumesData[familySlot] += miscibleVolume;
            familyMassesData[familySlot] += miscibleVolume * densities[index];
        }
    }
    if (distinctFamilyCount > 0U) {
        for (std::size_t slot = 0U; slot < activeSpeciesCount; ++slot) {
            const std::size_t index = activeIndicesBuffer[slot];
            const std::uint32_t family = inputs.speciesEquations[index]->conservedChemicalFamily;
            const double miscibleWeight = computeMiscibleLiquidWeight(liquidFractions[index]);
            if (family == 0U || !(miscibleWeight > 0.0)) {
                continue;
            }
            for (std::size_t familySlot = 0U; familySlot < distinctFamilyCount; ++familySlot) {
                if (familyIdsData[familySlot] == family) {
                    if (familyVolumesData[familySlot] > 0.0) {
                        const double familyDensity = familyMassesData[familySlot] / familyVolumesData[familySlot];
                        effectiveDensities[index] =
                            (1.0 - miscibleWeight) * densities[index] + miscibleWeight * familyDensity;
                    }
                    break;
                }
            }
        }
    }

    double interfaceMeanDensity = 0.0;
    for (std::size_t slot = 0U; slot < activeSpeciesCount; ++slot) {
        const std::size_t index = activeIndicesBuffer[slot];
        const double meanVolumeFraction =
            innerVolumes[index] * halfInverseInnerVolume + outerVolumes[index] * halfInverseOuterVolume;
        interfaceMeanDensity += meanVolumeFraction * effectiveDensities[index];
    }

    const double stokesPrefactor = inputs.interfaceGravityMetersPerSecondSquared / (18.0 * interfaceViscosity);
    double totalDesiredInwardVolume = 0.0;
    double totalDesiredOutwardVolume = 0.0;
    double totalRawInwardVolumeRate = 0.0;
    double totalRawOutwardVolumeRate = 0.0;
    double totalAvailableInwardVolume = 0.0;
    double totalAvailableOutwardVolume = 0.0;

    const double saturationArgument =
        inputs.precomputedSaturationArgument >= 0.0
            ? inputs.precomputedSaturationArgument
            : (inputs.maximumFractionPerSubstep < 1.0 ? -std::log1p(-inputs.maximumFractionPerSubstep)
                                                      : std::numeric_limits<double>::infinity());
    alignas(64) std::array<double, inlineSpeciesCapacity> pendingExpm1Arguments{};
    alignas(64) std::array<double, inlineSpeciesCapacity> pendingExpm1Values{};
    std::array<std::size_t, inlineSpeciesCapacity> pendingExpm1Species{};
    std::array<std::uint8_t, inlineSpeciesCapacity> pendingExpm1IsInward{};
    std::size_t pendingExpm1Count = 0U;

    const double areaOverOuterVolume = inputs.interfaceAreaSquareMeters / totalOuterVolume;
    const double areaOverInnerVolume = inputs.interfaceAreaSquareMeters / totalInnerVolume;
    for (std::size_t slot = 0U; slot < activeSpeciesCount; ++slot) {
        const std::size_t index = activeIndicesBuffer[slot];
        desiredInward[index] = 0.0;
        desiredOutward[index] = 0.0;
        const double diameter = inputs.speciesEquations[index]->characteristicDropletDiameterMeters;
        if (!(diameter > 0.0)) {
            continue;
        }
        const double densityContrast = effectiveDensities[index] - interfaceMeanDensity;
        const double squaredDiameter = diameter * diameter;
        if (densityContrast > 0.0 && outerVolumes[index] > 0.0) {
            const double settlingVelocity = stokesPrefactor * densityContrast * squaredDiameter;
            const double drainageRate = areaOverOuterVolume * settlingVelocity;
            totalRawInwardVolumeRate += outerVolumes[index] * drainageRate;
            totalAvailableInwardVolume += outerVolumes[index];
            const double exponentArgument = drainageRate * inputs.substepDurationSeconds;
            if (exponentArgument >= saturationArgument) {
                desiredInward[index] = outerVolumes[index] * inputs.maximumFractionPerSubstep;
                totalDesiredInwardVolume += desiredInward[index];
            } else if (pendingExpm1Count < inlineSpeciesCapacity) {
                pendingExpm1Arguments[pendingExpm1Count] = exponentArgument;
                pendingExpm1Species[pendingExpm1Count] = index;
                pendingExpm1IsInward[pendingExpm1Count] = 1U;
                ++pendingExpm1Count;
            } else {
                const double exchangeFraction =
                    std::min(inputs.maximumFractionPerSubstep, -std::expm1(-exponentArgument));
                desiredInward[index] = outerVolumes[index] * exchangeFraction;
                totalDesiredInwardVolume += desiredInward[index];
            }
        } else if (densityContrast < 0.0 && innerVolumes[index] > 0.0) {
            const double risingVelocity = stokesPrefactor * (-densityContrast) * squaredDiameter;
            const double riseRate = areaOverInnerVolume * risingVelocity;
            totalRawOutwardVolumeRate += innerVolumes[index] * riseRate;
            totalAvailableOutwardVolume += innerVolumes[index];
            const double exponentArgument = riseRate * inputs.substepDurationSeconds;
            if (exponentArgument >= saturationArgument) {
                desiredOutward[index] = innerVolumes[index] * inputs.maximumFractionPerSubstep;
                totalDesiredOutwardVolume += desiredOutward[index];
            } else if (pendingExpm1Count < inlineSpeciesCapacity) {
                pendingExpm1Arguments[pendingExpm1Count] = exponentArgument;
                pendingExpm1Species[pendingExpm1Count] = index;
                pendingExpm1IsInward[pendingExpm1Count] = 0U;
                ++pendingExpm1Count;
            } else {
                const double exchangeFraction =
                    std::min(inputs.maximumFractionPerSubstep, -std::expm1(-exponentArgument));
                desiredOutward[index] = innerVolumes[index] * exchangeFraction;
                totalDesiredOutwardVolume += desiredOutward[index];
            }
        }
    }
    if (pendingExpm1Count > 0U) {
        thermodynamics::evaluateOneMinusNegativeExpBatchHighway(pendingExpm1Arguments.data(), pendingExpm1Values.data(),
                                                                pendingExpm1Count);
        for (std::size_t slot = 0U; slot < pendingExpm1Count; ++slot) {
            const std::size_t speciesIndex = pendingExpm1Species[slot];
            const double exchangeFraction = std::min(inputs.maximumFractionPerSubstep, pendingExpm1Values[slot]);
            if (pendingExpm1IsInward[slot] != 0U) {
                desiredInward[speciesIndex] = outerVolumes[speciesIndex] * exchangeFraction;
                totalDesiredInwardVolume += desiredInward[speciesIndex];
            } else {
                desiredOutward[speciesIndex] = innerVolumes[speciesIndex] * exchangeFraction;
                totalDesiredOutwardVolume += desiredOutward[speciesIndex];
            }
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

    const bool hasInnerCellPressures = inputs.innerCellSpeciesPressures.size() == speciesCount;
    const bool hasOuterCellPressures = inputs.outerCellSpeciesPressures.size() == speciesCount;
    for (std::size_t slot = 0U; slot < activeSpeciesCount; ++slot) {
        const std::size_t index = activeIndicesBuffer[slot];
        const auto& equation = *inputs.speciesEquations[index];
        if (desiredInward[index] > 0.0) {
            const double maximumAllowedMass =
                inputs.maximumFractionPerSubstep * inputs.outerSpeciesMassesKilograms[index];
            const double movedMass =
                std::min(densities[index] * desiredInward[index] * inwardScale, maximumAllowedMass);
            const auto* outerPrecomputed = hasOuterCellPressures ? &inputs.outerCellSpeciesPressures[index] : nullptr;
            const double specificEnergy =
                evaluateSpeciesEnergy(equation, outerPressure, outerTemperature, outerPrecomputed);
            deltaMassIntoInnerKilograms[index] = movedMass;
            advectedEnergyIntoInner += movedMass * specificEnergy;
            totalInwardMass += movedMass;
        } else if (desiredOutward[index] > 0.0) {
            const double maximumAllowedMass =
                inputs.maximumFractionPerSubstep * inputs.innerSpeciesMassesKilograms[index];
            const double movedMass =
                std::min(densities[index] * desiredOutward[index] * outwardScale, maximumAllowedMass);
            const auto* innerPrecomputed = hasInnerCellPressures ? &inputs.innerCellSpeciesPressures[index] : nullptr;
            const double specificEnergy =
                evaluateSpeciesEnergy(equation, innerPressure, innerTemperature, innerPrecomputed);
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
