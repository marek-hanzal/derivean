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
} // namespace derivean::simulation::thermodynamics
