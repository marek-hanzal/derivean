#pragma once

#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <span>

namespace derivean::simulation::thermodynamics {

// Mass-averaged integral of (alpha(P') / rho(P')) dP' between upperPressurePascals and lowerPressurePascals
// using the exact Maxwell-conjugate Anderson-Gruneisen thermal expansion pressure integral.
[[nodiscard]] inline double computeStateAdiabaticPressureIntegral(const ThermodynamicState& cellState,
                                                                  std::span<const ComponentLaw> laws,
                                                                  double lowerPressurePascals,
                                                                  double upperPressurePascals) noexcept {
    if (!(lowerPressurePascals > upperPressurePascals)) {
        return 0.0;
    }
    double massSum = 0.0;
    double integralSum = 0.0;
    for (const auto& phase : cellState.components) {
        const auto* equation = findMaterialEquationOfState(laws, phase.component);
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        if (equation == nullptr || !(speciesMass > 0.0)) {
            continue;
        }
        const double deltaPressureIntegral = thermalExpansionPressureIntegralPascals(*equation, lowerPressurePascals) -
                                             thermalExpansionPressureIntegralPascals(*equation, upperPressurePascals);
        massSum += speciesMass;
        integralSum +=
            speciesMass *
            (equation->thermalExpansionCoefficientPerKelvin / equation->referenceDensityKilogramsPerCubicMeter) *
            deltaPressureIntegral;
    }
    return massSum > 0.0 ? (integralSum / massSum) : 0.0;
}

} // namespace derivean::simulation::thermodynamics
