#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "planet-surface-drop/schema/SurfaceDropTrial.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

bool DiagnosticHud::initializeSurfaceDropControls() {
    if (!document_) return false;
    auto controls = std::make_unique<SurfaceDropControls>();
    if (!controls->attach(*document_)) return false;
    surfaceDropControls_ = std::move(controls);
    return true;
}

bool DiagnosticHud::takeSurfaceDropRunRequest() noexcept {
    return surfaceDropControls_ && surfaceDropControls_->takeRunRequest();
}

void DiagnosticHud::publishSurfaceDrop(const SurfaceDropTrial& trial) {
    if (!document_ || !surfaceDropControls_) return;
    auto& document = *document_;
    const bool ready = trial.siteFractureAgeSeconds.has_value();
    auto* button = document.GetElementById("release-surface-ledge");
    if (ready && !trial.falling) button->RemoveAttribute("disabled");
    else button->SetAttribute("disabled", true);
    if (!ready) {
        setDocumentElementText(document, "surface-drop-state", "Waiting for break");
        setDocumentElementText(document, "surface-drop-layers", "—");
        setDocumentElementText(document, "surface-drop-heat", "—");
        return;
    }
    if (trial.fall.landed) {
        setDocumentElementText(document, "surface-drop-state", "Landed");
        setDocumentElementNumber(document, "surface-drop-layers", "1 (%.2f cm)", 100.0 * surfaceDropClearanceMeters);
    } else {
        setDocumentElementText(document, "surface-drop-state", trial.falling ? "Falling" : "Held by bond");
        setDocumentElementText(document, "surface-drop-layers", "0");
    }
    setDocumentElementNumber(document, "surface-drop-heat", "%.3f J", trial.fall.impactHeatJoules);
}

} // namespace derivean::application::ui
