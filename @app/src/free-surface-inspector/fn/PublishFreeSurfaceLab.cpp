#include "ui/service/DiagnosticHud.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

namespace derivean::application::ui {

void DiagnosticHud::publishFreeSurfaceLab(
    bool flatStart, double depthMeters, double massDriftKilograms, double energyDriftJoules) {
    if (!document_) return;
    setDocumentElementText(*document_, "free-surface-start", flatStart ? "Flat level" : "Raised band");
    setDocumentElementNumber(*document_, "free-surface-center", "%.3f m", depthMeters);
    setDocumentElementNumber(*document_, "free-surface-mass-drift", "%+.2e kg", massDriftKilograms);
    setDocumentElementNumber(*document_, "free-surface-energy-drift", "%+.2e J", energyDriftJoules);
}

} // namespace derivean::application::ui
