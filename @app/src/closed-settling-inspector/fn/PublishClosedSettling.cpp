#include "closed-settling-inspector/fn/PublishClosedSettling.hpp"

#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateClosedSettlingSphere.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishClosedSettling(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::settlingEnthalpy;
    const auto region = evaluateClosedSettlingSphere(referenceCoupledSettling, elapsedSeconds);
    if (!region) {
        return false;
    }
    inspector.updateClosedSettling(*region);
    return true;
}

} // namespace derivean::application::ui
