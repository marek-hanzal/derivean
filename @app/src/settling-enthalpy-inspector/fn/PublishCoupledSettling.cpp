#include "settling-enthalpy-inspector/fn/PublishCoupledSettling.hpp"

#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateCoupledSettling.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishCoupledSettling(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::settlingEnthalpy;
    const auto state = evaluateCoupledSettling(referenceCoupledSettling, elapsedSeconds);
    if (!state) {
        return false;
    }
    inspector.updateCoupledSettling(*state);
    return true;
}

} // namespace derivean::application::ui
