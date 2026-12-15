#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

namespace derivean::simulation::thermodynamics {
ComponentLaw ironLaw() {
    return makeMaterialComponentLaw<ironEquationOfState>();
}

ComponentLaw forsteriteLaw() {
    return makeMaterialComponentLaw<forsteriteEquationOfState>();
}
} // namespace derivean::simulation::thermodynamics
