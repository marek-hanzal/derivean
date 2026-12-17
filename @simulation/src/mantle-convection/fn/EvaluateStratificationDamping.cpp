#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::mantleConvection {

IsothermalMixtureDensity evaluateIsothermalIsobaricDensity(const world::MaterialFields& fields,
                                                           std::span<const thermodynamics::ComponentLaw> laws,
                                                           std::uint32_t cellIndex, double pressurePascals,
                                                           double temperatureKelvin) noexcept {
    double totalMassKilograms = 0.0;
    double totalVolumeCubicMeters = 0.0;
    double weightedThermalExpansion = 0.0;
    for (const auto& componentMass : world::componentsAt(fields, cellIndex)) {
        if (!(componentMass.kilograms > 0.0)) {
            continue;
        }
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentMass.component);
        if (equation == nullptr) {
            continue;
        }
        const auto properties =
            thermodynamics::evaluateMaterialProperties(*equation, pressurePascals, temperatureKelvin);
        const double specificVolume =
            properties.solidVolumeCubicMetersPerKilogram + properties.liquidVolumeCubicMetersPerKilogram;
        const double speciesVolume = componentMass.kilograms * specificVolume;
        totalMassKilograms += componentMass.kilograms;
        totalVolumeCubicMeters += speciesVolume;
        weightedThermalExpansion += speciesVolume * equation->thermalExpansionCoefficientPerKelvin;
    }
    if (!(totalMassKilograms > 0.0) || !(totalVolumeCubicMeters > 0.0)) {
        return {};
    }
    return IsothermalMixtureDensity{
        .densityKilogramsPerCubicMeter = totalMassKilograms / totalVolumeCubicMeters,
        .meanThermalExpansionPerKelvin = weightedThermalExpansion / totalVolumeCubicMeters,
    };
}

namespace {

[[nodiscard]] double computeStratificationDampingCore(const world::MaterialFields& fields,
                                                      std::span<const thermodynamics::ThermodynamicState> states,
                                                      std::span<const thermodynamics::ComponentLaw> laws,
                                                      std::uint32_t firstCellIndex, std::uint32_t secondCellIndex,
                                                      const MantleConvectionConfiguration& configuration,
                                                      bool symmetricMagnitude) noexcept {
    if (!configuration.enableChemicalStratificationBarrier) {
        return 1.0;
    }
    // Fast path: near-identical component mass fractions yield negligible chemical buoyancy ratio (B^4 < 1e-5).
    const auto firstComponents = world::componentsAt(fields, firstCellIndex);
    const auto secondComponents = world::componentsAt(fields, secondCellIndex);
    if (firstComponents.size() == secondComponents.size() && !firstComponents.empty()) {
        double firstMass = 0.0;
        double secondMass = 0.0;
        for (const auto& entry : firstComponents) {
            firstMass += entry.kilograms;
        }
        for (const auto& entry : secondComponents) {
            secondMass += entry.kilograms;
        }
        if (firstMass > 0.0 && secondMass > 0.0) {
            const double inverseFirstMass = 1.0 / firstMass;
            const double inverseSecondMass = 1.0 / secondMass;
            bool identicalComposition = true;
            for (std::size_t index = 0U; index < firstComponents.size(); ++index) {
                if (firstComponents[index].component != secondComponents[index].component ||
                    std::abs(firstComponents[index].kilograms * inverseFirstMass -
                             secondComponents[index].kilograms * inverseSecondMass) > 1.0e-3) {
                    identicalComposition = false;
                    break;
                }
            }
            if (identicalComposition) {
                return 1.0;
            }
        }
    }
    const double midpointPressure =
        0.5 * (states[firstCellIndex].pressurePascals + states[secondCellIndex].pressurePascals);
    const double midpointTemperature =
        0.5 * (states[firstCellIndex].temperatureKelvin + states[secondCellIndex].temperatureKelvin);
    const auto firstChemical =
        evaluateIsothermalIsobaricDensity(fields, laws, firstCellIndex, midpointPressure, midpointTemperature);
    const auto secondChemical =
        evaluateIsothermalIsobaricDensity(fields, laws, secondCellIndex, midpointPressure, midpointTemperature);
    const double signedDensityJump =
        firstChemical.densityKilogramsPerCubicMeter - secondChemical.densityKilogramsPerCubicMeter;
    const double chemicalDensityJump = symmetricMagnitude ? std::abs(signedDensityJump) : signedDensityJump;
    if (!(chemicalDensityJump > 0.0)) {
        return 1.0;
    }
    const double meanDensity =
        0.5 * (firstChemical.densityKilogramsPerCubicMeter + secondChemical.densityKilogramsPerCubicMeter);
    const double meanExpansion =
        0.5 * (firstChemical.meanThermalExpansionPerKelvin + secondChemical.meanThermalExpansionPerKelvin);
    const double thermalDensityScale =
        std::max(meanDensity * meanExpansion * configuration.chemicalStratificationReferenceContrastKelvin,
                 1.0e-6 * meanDensity);
    const double stabilityRatio =
        chemicalDensityJump / (thermalDensityScale * std::max(configuration.criticalChemicalBuoyancyRatio, 1.0e-6));
    const double squared = stabilityRatio * stabilityRatio;
    return 1.0 / (1.0 + squared * squared);
}

} // namespace

double computeRadialStratificationDampingFactor(const world::MaterialFields& fields,
                                                std::span<const thermodynamics::ThermodynamicState> states,
                                                std::span<const thermodynamics::ComponentLaw> laws,
                                                std::uint32_t lowerCellIndex, std::uint32_t upperCellIndex,
                                                const MantleConvectionConfiguration& configuration) noexcept {
    return computeStratificationDampingCore(fields, states, laws, lowerCellIndex, upperCellIndex, configuration, false);
}

double computeSymmetricStratificationContinuityFactor(const world::MaterialFields& fields,
                                                      std::span<const thermodynamics::ThermodynamicState> states,
                                                      std::span<const thermodynamics::ComponentLaw> laws,
                                                      std::uint32_t firstCellIndex, std::uint32_t secondCellIndex,
                                                      const MantleConvectionConfiguration& configuration) noexcept {
    return computeStratificationDampingCore(fields, states, laws, firstCellIndex, secondCellIndex, configuration, true);
}

} // namespace derivean::simulation::mantleConvection
