#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

namespace derivean::application::ui {

bool DiagnosticHud::initializeSurfaceHeatingControls() {
    if (!document_) return false;
    auto controls = std::make_unique<SurfaceHeatingControls>();
    if (!controls->attach(*document_)) return false;
    surfaceHeatingControls_ = std::move(controls);
    return true;
}

std::optional<simulation::postImpact::MantleConvection> DiagnosticHud::takeSurfaceHeatingSelection() noexcept {
    return surfaceHeatingControls_ ? surfaceHeatingControls_->takeSelection() : std::nullopt;
}

void DiagnosticHud::publishSurfaceHeating(const SurfaceCoolingReadings& readings) {
    if (!document_) return;
    auto& document = *document_;
    using namespace simulation::postImpact;
    const auto& patch = readings.patch;
    const bool sameSupply = readings.centerConvection == MantleConvection::Enabled;
    document.GetElementById("surface-same-supply")->SetClass("is-active", sameSupply);
    document.GetElementById("surface-center-conduction")->SetClass("is-active", !sameSupply);
    const auto& center = patch.columns[postImpactPatchCenterIndex];
    setDocumentElementNumber(document, "surface-center-temperature", "%.1f K", center.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "surface-side-temperature", "%.1f K", patch.columns[postImpactPatchSideIndex].surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "surface-corner-temperature", "%.1f K", patch.columns[postImpactPatchCornerIndex].surfaceTemperatureKelvin);
    if (center.solidDepthMeters < 1.0) {
        setDocumentElementNumber(document, "surface-center-solid", "%.2f mm", 1000.0 * center.solidDepthMeters);
    } else {
        setDocumentElementNumber(document, "surface-center-solid", "%.2f m", center.solidDepthMeters);
    }
    const double centerHeat = patch.centerToNeighborsJoulesPerSquareMeter;
    setDocumentElementText(document, "surface-lateral-direction", centerHeat < 0.0 ?
        "Heat into center" : (centerHeat > 0.0 ? "Heat out of center" : "Heat across center rim"));
    setDocumentElementNumber(document, "surface-lateral-energy", "%.3e J/m²", std::abs(centerHeat));
    double emitted = 0.0;
    for (const auto& column : patch.columns) emitted += column.radiatedEnergyJoulesPerSquareMeter;
    setDocumentElementNumber(document, "surface-patch-energy-drift", "%+.2e", patch.energyResidualJoulesPerSquareMeter / std::max(1.0, emitted));
}

} // namespace derivean::application::ui
