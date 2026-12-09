#include "ui/service/DiagnosticHud.hpp"

#include "free-surface-bending/schema/FreeSurfaceBendingTrial.hpp"
#include "free-surface-bending-inspector/fn/PublishFreeSurfaceBendingStress.hpp"
#include "free-surface-crack-growth-inspector/fn/PublishFreeSurfaceCrackGrowth.hpp"
#include "free-surface-crack-transfer-inspector/fn/PublishFreeSurfaceCrackTransfer.hpp"
#include "free-surface-fracture-inspector/fn/PublishFreeSurfaceFractureScreening.hpp"
#include "free-surface-inspector/fn/PublishStripProfile.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

[[nodiscard]] const char* describeTrial(FreeSurfaceBendingTrial::Status status) noexcept {
    using Status = FreeSurfaceBendingTrial::Status;
    switch (status) {
        case Status::Ready: return "";
        case Status::WaitingForSkin: return "Waiting for a continuous skin";
        case Status::WaitingForLiquid: return "Liquid support required";
        case Status::Loaded: return "Loaded";
        case Status::Unloaded: return "Unloaded";
        case Status::Invalid: return "Could not solve the strip";
    }
    return "";
}

void publishLocalPressure(Rml::ElementDocument& document,
    const std::optional<simulation::localStripPressure::LocalStripPressureReading>& reading) {
    auto* panel = document.GetElementById("free-surface-local-pressure");
    if (!panel) return;
    panel->SetProperty("display", reading ? "block" : "none");
    if (!reading) return;

    setDocumentElementNumber(document, "free-surface-local-pressure-head", "%+.3f kPa", reading->appliedPressurePascals / 1000.0);
    char comparison[64];
    std::snprintf(comparison, sizeof(comparison), "%+.2f / %+.2f N", reading->intactForceAcrossFaceNewtons,
        reading->openForceAcrossFaceNewtons);
    setDocumentElementText(document, "free-surface-local-pressure-force", comparison);
    const auto receiver = reading->cutFaceIndex;
    std::snprintf(comparison, sizeof(comparison), "%+.3f / %+.3f mm", 1000.0 * reading->intact.deflectionsMeters[receiver],
        1000.0 * reading->open.deflectionsMeters[receiver]);
    setDocumentElementText(document, "free-surface-local-pressure-displacement", comparison);
}

} // namespace

bool DiagnosticHud::initializeFreeSurfaceBendingControls() {
    if (!document_) return false;
    auto controls = std::make_unique<FreeSurfaceBendingControls>();
    if (!controls->attach(*document_)) return false;
    freeSurfaceBendingControls_ = std::move(controls);
    return true;
}

std::optional<FreeSurfaceBendingAction> DiagnosticHud::takeFreeSurfaceBendingAction() noexcept {
    if (!freeSurfaceBendingControls_) return std::nullopt;
    return freeSurfaceBendingControls_->takeAction();
}

void DiagnosticHud::publishFreeSurfaceBending(const FreeSurfaceBendingTrial& trial) {
    if (!document_) return;
    auto& document = *document_;
    publishFreeSurfaceCrackGrowth(document, trial);
    publishFreeSurfaceCrackTransfer(document, trial.crackTransfer);
    setDocumentElementText(document, "free-surface-bending-status", describeTrial(trial.status));
    auto* readings = document.GetElementById("free-surface-bending-readings");
    if (!readings) return;
    if (trial.stiffnessOffsetsMeters.empty()) {
        readings->SetProperty("display", "none");
        return;
    }
    readings->SetProperty("display", "block");
    char skin[48];
    std::snprintf(skin, sizeof(skin), "%.2f–%.2f mm", 1000.0 * trial.minimumSkinMeters, 1000.0 * trial.maximumSkinMeters);
    setDocumentElementText(document, "free-surface-bending-skin", skin);
    setDocumentElementNumber(document, "free-surface-bending-pressure", "%.2f kPa", trial.peakLoadPascals / 1000.0);
    setDocumentElementNumber(document, "free-surface-bending-peak", "%.3f mm", 1000.0 * trial.peakDeflectionMeters);
    setDocumentElementNumber(document, "free-surface-bending-energy", "%.3f J", trial.bendingEnergyJoules);
    constexpr double halfDisplayIncrementMeters = 0.0005 / 1000.0;
    const double scale = trial.peakStiffnessOffsetMeters < halfDisplayIncrementMeters ? 0.0 : trial.peakStiffnessOffsetMeters;
    setDocumentElementNumber(document, "free-surface-bending-scale", "±%.3f mm", 1000.0 * scale);
    publishStripProfile(document, "free-surface-bending-profile", trial.stiffnessOffsetsMeters, scale);
    publishFreeSurfaceBendingStress(document, trial.upperBendingStressPascals, freeSurfaceLab::channelGeometry.cellLengthMeters);
    publishFreeSurfaceFractureScreening(document, trial.fractureScreening);
    publishLocalPressure(document, trial.localPressure);
}

} // namespace derivean::application::ui
