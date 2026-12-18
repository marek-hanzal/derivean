#pragma once
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include <cstdint>
#include <span>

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
[[nodiscard]] ComponentLaw basaltLaw();
[[nodiscard]] ComponentLaw felsicLaw();
[[nodiscard]] ComponentLaw eclogiteLaw();
[[nodiscard]] ComponentLaw sulfurLaw();
[[nodiscard]] ComponentLaw waterLaw();
[[nodiscard]] std::span<const ComponentLaw> defaultComponentLaws() noexcept;
[[nodiscard]] const MaterialEquationOfState* findMaterialEquationOfState(std::span<const ComponentLaw> laws,
                                                                         std::uint32_t component) noexcept;
// Maps a component key to its conserved chemical family bucket (or a unique per-component bucket when family == 0).
[[nodiscard]] std::uint64_t conservedChemicalFamilyBucket(std::span<const ComponentLaw> laws,
                                                          std::uint32_t component) noexcept;
} // namespace derivean::simulation::thermodynamics
