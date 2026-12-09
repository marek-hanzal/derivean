#include "free-surface-crack-transfer-inspector/fn/PublishFreeSurfaceCrackTransfer.hpp"

#include "free-surface-crack-transfer/constant/FreeSurfaceTransferSpecimen.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

using Status = simulation::floatingCrackTransfer::FloatingCrackTransferResult::Status;

[[nodiscard]] const char* describeTransfer(Status status) noexcept {
    switch (status) {
        case Status::BothFacesRequireTension: return "Both flaws must be in tension";
        case Status::BelowThreshold: return "Second flaw below threshold";
        case Status::AlreadyAtThreshold: return "Already at threshold with first held";
        case Status::GrowthUnresolved: return "Second tip reached threshold, advance unresolved";
        case Status::Triggered: return "Second flaw triggered by first";
    }
    return "";
}

} // namespace

void publishFreeSurfaceCrackTransfer(Rml::ElementDocument& document,
    const std::optional<simulation::floatingCrackTransfer::FloatingCrackTransferResult>& transfer) {
    auto* readings = document.GetElementById("free-surface-crack-transfer-readings");
    if (!readings) return;
    const bool solvedPair = transfer && transfer->firstGrowth && transfer->secondGrowth;
    readings->SetProperty("display", solvedPair ? "block" : "none");
    constexpr double positionMeters = (static_cast<double>(freeSurfaceTransferSpecimen.cell) + 0.5) *
        freeSurfaceLab::channelGeometry.cellLengthMeters;
    setDocumentElementNumber(document, "free-surface-crack-transfer-location", "%.1f m from west", positionMeters);
    setDocumentElementText(document, "free-surface-crack-transfer-status",
        transfer ? describeTransfer(transfer->status) : "Could not solve the crack pair");
    if (!solvedPair) return;

    const auto& first = *transfer->firstGrowth;
    const auto& second = *transfer->secondGrowth;
    constexpr double toughness = freeSurfaceTransferSpecimen.toughnessPascalRootMeters;
    setDocumentElementNumber(document, "free-surface-crack-transfer-held-margin", "%+.1f Pa·√m",
        transfer->secondIntensityWithFirstHeldPascalRootMeters - toughness);
    setDocumentElementNumber(document, "free-surface-crack-transfer-grown-margin", "%+.1f Pa·√m",
        second.initialIntensityPascalRootMeters - toughness);
    char depth[48];
    std::snprintf(depth, sizeof(depth), "%.3f → %.3f mm", 1000.0 * second.initialDepthMeters, 1000.0 * second.finalDepthMeters);
    setDocumentElementText(document, "free-surface-crack-transfer-depth-label",
        second.status == simulation::floatingCrackGrowth::FloatingCrackGrowthResult::Status::AtFitLimit
            ? "Depth to fit limit" : "Flaw depth");
    setDocumentElementText(document, "free-surface-crack-transfer-depth", depth);
    setDocumentElementNumber(document, "free-surface-crack-transfer-fracture-work", "%.3f mJ", 1000.0 * second.fractureWorkJoules);
    setDocumentElementNumber(document, "free-surface-crack-transfer-energy-residual", "%+.2e J",
        first.energyResidualJoules + second.energyResidualJoules);
}

} // namespace derivean::application::ui
