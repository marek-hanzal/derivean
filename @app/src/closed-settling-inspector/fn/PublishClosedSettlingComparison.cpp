#include "closed-settling-inspector/fn/PublishClosedSettlingComparison.hpp"

#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateClosedSettlingSphere.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishClosedSettlingComparison(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::settlingEnthalpy;
    const auto uniform = evaluateClosedSettlingSphere(referenceCoupledSettling, elapsedSeconds);
    const auto seeded = evaluateClosedSettlingSphere(
        referenceCoupledSettling, elapsedSeconds, simulation::radialSegregation::referenceCompositionSeed);
    if (!uniform || !seeded) {
        return false;
    }
    inspector.updateClosedSettling(*uniform, *seeded);
    return true;
}

} // namespace derivean::application::ui
