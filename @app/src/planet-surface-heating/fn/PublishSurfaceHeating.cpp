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
    const auto& columns = readings.columns;
    const bool sameSupply = readings.eastConvection == simulation::postImpact::MantleConvection::Enabled;
    document.GetElementById("surface-same-supply")->SetClass("is-active", sameSupply);
    document.GetElementById("surface-east-conduction")->SetClass("is-active", !sameSupply);
    setDocumentElementNumber(document, "surface-west-temperature", "%.1f K", columns.west.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "surface-east-temperature", "%.1f K", columns.east.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "surface-west-solid", "%.2f mm", 1000.0 * columns.west.solidDepthMeters);
    setDocumentElementNumber(document, "surface-east-solid", "%.2f mm", 1000.0 * columns.east.solidDepthMeters);
    setDocumentElementText(document, "surface-lateral-direction", columns.westToEastJoulesPerSquareMeter < 0.0 ?
        "Heat east → west" : (columns.westToEastJoulesPerSquareMeter > 0.0 ? "Heat west → east" : "Lateral heat"));
    setDocumentElementNumber(document, "surface-lateral-energy", "%.3e J/m²", std::abs(columns.westToEastJoulesPerSquareMeter));
    const double emitted = columns.west.radiatedEnergyJoulesPerSquareMeter + columns.east.radiatedEnergyJoulesPerSquareMeter;
    setDocumentElementNumber(document, "surface-pair-energy-drift", "%+.2e", columns.energyResidualJoulesPerSquareMeter / std::max(1.0, emitted));
}

} // namespace derivean::application::ui
