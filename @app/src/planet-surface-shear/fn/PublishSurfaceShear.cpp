#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "planet-surface-shear/schema/SurfaceShearTrial.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

bool DiagnosticHud::initializeSurfaceShearControls() {
    if (!document_) return false;
    auto controls = std::make_unique<SurfaceShearControls>();
    if (!controls->attach(*document_)) return false;
    surfaceShearControls_ = std::move(controls);
    return true;
}

bool DiagnosticHud::takeSurfaceShearRunRequest() noexcept {
    return surfaceShearControls_ && surfaceShearControls_->takeRunRequest();
}

void DiagnosticHud::publishSurfaceShear(const SurfaceShearTrial& trial) {
    if (!document_ || !surfaceShearControls_) return;
    auto& document = *document_;
    const bool ready = trial.fractureAgeSeconds.has_value();
    auto* button = document.GetElementById("run-surface-shear");
    if (ready && !trial.running) button->RemoveAttribute("disabled");
    else button->SetAttribute("disabled", true);
    if (!ready) {
        setDocumentElementText(document, "surface-shear-status", "Waiting for break");
        setDocumentElementText(document, "surface-shear-travel", "—");
        setDocumentElementText(document, "surface-shear-speeds", "—");
        setDocumentElementText(document, "surface-shear-heat", "—");
        setDocumentElementText(document, "surface-shear-impulse", "—");
        return;
    }
    setDocumentElementText(document, "surface-shear-status", trial.running ? "Running" : trial.elapsedSeconds > 0.0 ? "Complete" : "Ready");
    const auto& travel = trial.travel;
    setDocumentElementNumber(document, "surface-shear-travel", "%+.3f m", travel.secondDisplacementMeters);
    char speeds[64];
    std::snprintf(speeds, sizeof(speeds), "%.3f / %.3f m/s",
        travel.momentum.secondMomentumKilogramMetersPerSecond / surfaceShearFace.secondMassKilograms,
        travel.momentum.firstMomentumKilogramMetersPerSecond / surfaceShearFace.firstMassKilograms);
    setDocumentElementText(document, "surface-shear-speeds", speeds);
    setDocumentElementNumber(document, "surface-shear-heat", "%.3f mJ", 1000.0 * travel.momentum.accumulatedHeatJoules);
    setDocumentElementNumber(document, "surface-shear-impulse", "%+.4f N s", travel.momentum.secondMomentumKilogramMetersPerSecond);
}

} // namespace derivean::application::ui
