#pragma once
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

namespace derivean::simulation::thermodynamics {
template <const MaterialEquationOfState& equation> [[nodiscard]] constexpr ComponentLaw makeMaterialComponentLaw() {
    return {
        .component = equation.component,
        .minimumPressurePascals = 0.0,
        .maximumPressurePascals = equation.maximumPressurePascals,
        .minimumSpecificInternalEnergyJoulesPerKilogram = 0.0,
        .temperatureRange =
            [](double pressurePascals, EvaluationPurpose purpose) {
                return evaluateMaterialTemperatureRange(equation, pressurePascals, purpose);
            },
        .evaluate =
            [](double pressurePascals, double temperatureKelvin, EvaluationPurpose purpose) {
                return evaluateMaterialEquilibrium(equation, pressurePascals, temperatureKelvin, purpose);
            },
        .solidusIntersectionPascals = std::nullopt,
        .equationOfState = equation,
    };
}

[[nodiscard]] ComponentLaw ironLaw();
[[nodiscard]] ComponentLaw forsteriteLaw();
} // namespace derivean::simulation::thermodynamics
