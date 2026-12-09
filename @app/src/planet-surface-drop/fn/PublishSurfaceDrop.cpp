#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceLedge(const simulation::postImpact::PostImpactLedgeReading& ledge) {
    if (!document_) return;
    auto& document = *document_;
    if (!ledge.solid) {
        setDocumentElementText(document, "surface-drop-state", "Not solid");
        setDocumentElementText(document, "surface-drop-layers", "—");
        setDocumentElementText(document, "surface-drop-heat", "—");
        return;
    }
    if (ledge.fall && ledge.fall->landed) {
        setDocumentElementText(document, "surface-drop-state", "Landed");
        setDocumentElementNumber(document, "surface-drop-layers", "1 (%.2f cm)", 100.0 * surfaceDropClearanceMeters);
    } else {
        setDocumentElementText(document, "surface-drop-state", ledge.fall ? "Falling" : "Held by bond");
        setDocumentElementText(document, "surface-drop-layers", "0");
    }
    setDocumentElementNumber(document, "surface-drop-heat", "%.3f J", ledge.fall ? ledge.fall->impactHeatJoules : 0.0);
}

} // namespace derivean::application::ui
