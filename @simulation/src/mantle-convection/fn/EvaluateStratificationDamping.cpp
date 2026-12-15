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

double computeRadialStratificationDampingFactor(const world::MaterialFields& fields,
                                                std::span<const thermodynamics::ThermodynamicState> states,
                                                std::span<const thermodynamics::ComponentLaw> laws,
                                                std::uint32_t lowerCellIndex, std::uint32_t upperCellIndex,
                                                const MantleConvectionConfiguration& configuration) noexcept {
    if (!configuration.enableChemicalStratificationBarrier) {
        return 1.0;
    }
    // Fast path: near-identical component mass fractions yield negligible chemical buoyancy ratio (B^4 < 1e-5).
    const auto lowerComponents = world::componentsAt(fields, lowerCellIndex);
    const auto upperComponents = world::componentsAt(fields, upperCellIndex);
    if (lowerComponents.size() == upperComponents.size() && !lowerComponents.empty()) {
        double lowerMass = 0.0;
        double upperMass = 0.0;
        for (const auto& entry : lowerComponents) {
            lowerMass += entry.kilograms;
        }
        for (const auto& entry : upperComponents) {
            upperMass += entry.kilograms;
        }
        if (lowerMass > 0.0 && upperMass > 0.0) {
            bool identicalComposition = true;
            for (std::size_t index = 0U; index < lowerComponents.size(); ++index) {
                if (lowerComponents[index].component != upperComponents[index].component ||
                    std::abs(lowerComponents[index].kilograms / lowerMass -
                             upperComponents[index].kilograms / upperMass) > 1.0e-3) {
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
        0.5 * (states[lowerCellIndex].pressurePascals + states[upperCellIndex].pressurePascals);
    const double midpointTemperature =
        0.5 * (states[lowerCellIndex].temperatureKelvin + states[upperCellIndex].temperatureKelvin);
    const auto lowerChemical =
        evaluateIsothermalIsobaricDensity(fields, laws, lowerCellIndex, midpointPressure, midpointTemperature);
    const auto upperChemical =
        evaluateIsothermalIsobaricDensity(fields, laws, upperCellIndex, midpointPressure, midpointTemperature);
    const double chemicalDensityJump =
        lowerChemical.densityKilogramsPerCubicMeter - upperChemical.densityKilogramsPerCubicMeter;
    if (!(chemicalDensityJump > 0.0)) {
        return 1.0;
    }
    const double meanDensity =
        0.5 * (lowerChemical.densityKilogramsPerCubicMeter + upperChemical.densityKilogramsPerCubicMeter);
    const double meanExpansion =
        0.5 * (lowerChemical.meanThermalExpansionPerKelvin + upperChemical.meanThermalExpansionPerKelvin);
    const double thermalDensityScale =
        std::max(meanDensity * meanExpansion * configuration.chemicalStratificationReferenceContrastKelvin,
                 1.0e-6 * meanDensity);
    const double stabilityRatio =
        chemicalDensityJump / (thermalDensityScale * std::max(configuration.criticalChemicalBuoyancyRatio, 1.0e-6));
    const double squared = stabilityRatio * stabilityRatio;
    return 1.0 / (1.0 + squared * squared);
}

} // namespace derivean::simulation::mantleConvection
