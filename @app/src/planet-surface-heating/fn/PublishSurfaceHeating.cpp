#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-bond/fn/PublishLidBondReadings.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-fracture/fn/PublishCrustFracture.hpp"
#include "planet-surface-strip/fn/PublishSurfaceStrip.hpp"
#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

namespace derivean::application::ui {

namespace {

void publishDepth(Rml::ElementDocument& document, const char* identifier, double meters) {
    if (meters < 1.0) {
        setDocumentElementNumber(document, identifier, "%.2f mm", 1000.0 * meters);
    } else {
        setDocumentElementNumber(document, identifier, "%.2f m", meters);
    }
}

} // namespace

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

void DiagnosticHud::publishSurfaceHeating(const SurfaceCoolingReadings& readings, const engine::surfaceExplorer::SurfaceRelief& relief) {
    if (!document_) return;
    auto& document = *document_;
    using namespace simulation::postImpact;
    const auto& patch = readings.patch;
    const bool sameSupply = readings.centerConvection == MantleConvection::Enabled;
    document.GetElementById("surface-same-supply")->SetClass("is-active", sameSupply);
    document.GetElementById("surface-center-conduction")->SetClass("is-active", !sameSupply);
    const auto& center = patch.columns[postImpactPatchCenterIndex];
    setDocumentElementNumber(document, "surface-center-temperature", "%.1f K", center.surfaceTemperatureKelvin);
    const auto& side = patch.columns[postImpactPatchSideIndex];
    setDocumentElementNumber(document, "surface-side-temperature", "%.1f K", side.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "surface-corner-temperature", "%.1f K", patch.columns[postImpactPatchCornerIndex].surfaceTemperatureKelvin);
    publishDepth(document, "surface-center-solid", center.solidDepthMeters);
    using engine::surfaceExplorer::surfaceVoxelColumnElevationMeters;
    const double centerElevation = surfaceVoxelColumnElevationMeters(relief.columns[postImpactPatchCenterIndex]);
    const double rimElevation = surfaceVoxelColumnElevationMeters(relief.columns[postImpactPatchSideIndex]);
    setDocumentElementNumber(document, "surface-center-rim-elevation", "%+.4f m", centerElevation - rimElevation);
    setDocumentElementNumber(document, "surface-center-solid-shrinkage", "%.4f m³/m²",
        std::max(0.0, -center.solidCoolingVolumeChangeCubicMetersPerSquareMeter));
    publishDepth(document, "center-lid-overlap", std::min(center.solidDepthMeters, side.solidDepthMeters));
    const auto& lid = patch.centerLidStress;
    publishDepth(document, "center-lid-shortening", std::max(0.0, -lid.freeMeanStrain * postImpactColumnWidthMeters));
    setDocumentElementNumber(document, "center-lid-free-tension", "%.2f MPa", lid.freePeakTensionPascals * 1.0e-6);
    setDocumentElementNumber(document, "center-lid-held-tension", "%.2f MPa", lid.heldMeanTensionPascals * 1.0e-6);
    publishCrustFracture(document, patch.centerLidFracture, !sameSupply);
    publishLidBondReadings(document, patch.centerLidBond);
    publishSurfaceStrip(document, readings);
    const double centerHeat = patch.centerToNeighborsJoulesPerSquareMeter;
    setDocumentElementText(document, "surface-lateral-direction", centerHeat < 0.0 ?
        "Heat into center" : (centerHeat > 0.0 ? "Heat out of center" : "Heat across center rim"));
    setDocumentElementNumber(document, "surface-lateral-energy", "%.3e J/m²", std::abs(centerHeat));
    double emitted = 0.0;
    for (const auto& column : patch.columns) emitted += column.radiatedEnergyJoulesPerSquareMeter;
    setDocumentElementNumber(document, "surface-patch-energy-drift", "%+.2e", patch.energyResidualJoulesPerSquareMeter / std::max(1.0, emitted));
}

} // namespace derivean::application::ui
