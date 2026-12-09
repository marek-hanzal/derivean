#include "segregation-inspector/fn/PublishSegregationComparison.hpp"

#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "radial-segregation/fn/EvaluateRadialSegregation.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishSegregationComparison(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::radialSegregation;
    const auto uniform = evaluateRadialSegregation(referenceRadialSegregation, elapsedSeconds);
    const auto seeded = evaluateRadialSegregation(referenceRadialSegregation, elapsedSeconds, referenceCompositionSeed);
    if (!uniform || !seeded) {
        return false;
    }
    inspector.updateSegregation(*uniform, *seeded);
    return true;
}

} // namespace derivean::application::ui
