#pragma once
#include "thermodynamics/schema/ComponentLaw.hpp"
#include <span>

namespace derivean::simulation::thermodynamics {
template <const MaterialEquationOfState& equation> [[nodiscard]] constexpr ComponentLaw makeMaterialComponentLaw() {
    return {
        .component = equation.component,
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
} // namespace derivean::simulation::thermodynamics
