#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include <array>

namespace derivean::simulation::thermodynamics {
ComponentLaw ironLaw() {
    return makeMaterialComponentLaw<ironEquationOfState>();
}

ComponentLaw forsteriteLaw() {
    return makeMaterialComponentLaw<forsteriteEquationOfState>();
}

std::span<const ComponentLaw> defaultComponentLaws() noexcept {
    static const std::array<ComponentLaw, 2> laws{ironLaw(), forsteriteLaw()};
    return laws;
}

const MaterialEquationOfState* findMaterialEquationOfState(std::span<const ComponentLaw> laws,
                                                           std::uint32_t component) noexcept {
    for (const auto& law : laws) {
        if (law.component == component) {
            return &law.equationOfState;
        }
    }
    return nullptr;
}
} // namespace derivean::simulation::thermodynamics
