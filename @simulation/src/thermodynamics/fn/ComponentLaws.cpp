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

ComponentLaw basaltLaw() {
    return makeMaterialComponentLaw<basaltEquationOfState>();
}

ComponentLaw felsicLaw() {
    return makeMaterialComponentLaw<felsicEquationOfState>();
}

ComponentLaw eclogiteLaw() {
    return makeMaterialComponentLaw<eclogiteEquationOfState>();
}

ComponentLaw sulfurLaw() {
    return makeMaterialComponentLaw<sulfurEquationOfState>();
}

ComponentLaw waterLaw() {
    return makeMaterialComponentLaw<waterEquationOfState>();
}

std::span<const ComponentLaw> defaultComponentLaws() noexcept {
    static const std::array<ComponentLaw, 7> laws{
        ironLaw(), forsteriteLaw(), basaltLaw(), felsicLaw(), eclogiteLaw(), sulfurLaw(), waterLaw(),
    };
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

std::uint64_t conservedChemicalFamilyBucket(std::span<const ComponentLaw> laws, std::uint32_t component) noexcept {
    const auto* equation = findMaterialEquationOfState(laws, component);
    if (equation != nullptr && equation->conservedChemicalFamily != 0U) {
        return static_cast<std::uint64_t>(equation->conservedChemicalFamily);
    }
    return (1ULL << 32U) | static_cast<std::uint64_t>(component);
}
} // namespace derivean::simulation::thermodynamics
