#include "free-surface-crack-growth-inspector/fn/PublishFreeSurfaceCrackGrowth.hpp"

#include "free-surface-crack-growth/constant/FreeSurfaceCrackSpecimen.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

using GrowthStatus = simulation::floatingCrackGrowth::FloatingCrackGrowthResult::Status;

[[nodiscard]] const char* describeGrowth(GrowthStatus status) noexcept {
    switch (status) {
        case GrowthStatus::NoOpeningLoad: return "No opening load";
        case GrowthStatus::BelowThreshold: return "Below growth threshold";
        case GrowthStatus::IncrementLimited: return "Next increment unresolved";
        case GrowthStatus::AtFitLimit: return "Reached fit limit";
    }
    return "";
}

} // namespace

void publishFreeSurfaceCrackGrowth(Rml::ElementDocument& document, const FreeSurfaceBendingTrial& trial) {
    auto* panel = document.GetElementById("free-surface-crack-growth");
    auto* readings = document.GetElementById("free-surface-crack-growth-readings");
    if (!panel || !readings) return;
    panel->SetProperty("display", trial.stiffnessOffsetsMeters.empty() ? "none" : "block");
    const auto& reportedGrowth = trial.crackTransfer && trial.crackTransfer->firstGrowth
        ? trial.crackTransfer->firstGrowth : trial.crackGrowth;
    readings->SetProperty("display", reportedGrowth ? "block" : "none");
    if (!reportedGrowth) {
        setDocumentElementText(document, "free-surface-crack-status", "Could not solve the crack trial");
        return;
    }

    const auto& growth = *reportedGrowth;
    constexpr std::size_t sample = freeSurfaceCrackSpecimen.cell - 1;
    static_assert(sample >= 2 && sample + 2 < freeSurfaceLab::channelCellCount - 2);
    constexpr double cellLengthMeters = freeSurfaceLab::channelGeometry.cellLengthMeters;
    constexpr double positionMeters = (static_cast<double>(freeSurfaceCrackSpecimen.cell) + 0.5) * cellLengthMeters;
    constexpr double pascalsPerMegapascal = 1.0e6;
    char text[96];
    setDocumentElementText(document, "free-surface-crack-status", describeGrowth(growth.status));
    setDocumentElementNumber(document, "free-surface-crack-location", "%.1f m from west", positionMeters);
    std::snprintf(text, sizeof(text), "%.2f → %.2f mm", 1000.0 * growth.initialDepthMeters, 1000.0 * growth.finalDepthMeters);
    setDocumentElementText(document, "free-surface-crack-depth", text);
    std::snprintf(text, sizeof(text), "%.3f / %.3f MPa·√m", growth.initialIntensityPascalRootMeters / pascalsPerMegapascal,
        freeSurfaceCrackSpecimen.toughnessPascalRootMeters / pascalsPerMegapascal);
    setDocumentElementText(document, "free-surface-crack-intensity", text);
    std::snprintf(text, sizeof(text), "%.2f → %.2f%%", 100.0 * growth.initialStiffnessScale, 100.0 * growth.finalStiffnessScale);
    setDocumentElementText(document, "free-surface-crack-stiffness", text);
    setDocumentElementNumber(document, "free-surface-crack-local-stress", "%+.1f Pa", growth.upperStressChangePascals[sample]);
    setDocumentElementNumber(document, "free-surface-crack-neighbor-distance", "%g m west / east", cellLengthMeters);
    setDocumentElementNumber(document, "free-surface-crack-second-neighbor-distance", "%g m west / east", 2.0 * cellLengthMeters);
    std::snprintf(text, sizeof(text), "%+.1f / %+.1f Pa", growth.upperStressChangePascals[sample - 1], growth.upperStressChangePascals[sample + 1]);
    setDocumentElementText(document, "free-surface-crack-neighbor-stress", text);
    std::snprintf(text, sizeof(text), "%+.1f / %+.1f Pa", growth.upperStressChangePascals[sample - 2], growth.upperStressChangePascals[sample + 2]);
    setDocumentElementText(document, "free-surface-crack-second-neighbor-stress", text);
    setDocumentElementNumber(document, "free-surface-crack-wave-work", "%+.3f mJ", 1000.0 * growth.waveWorkJoules);
    setDocumentElementNumber(document, "free-surface-crack-stored-change", "%+.3f mJ", 1000.0 * growth.storedEnergyChangeJoules);
    setDocumentElementNumber(document, "free-surface-crack-fracture-work", "%.3f mJ", 1000.0 * growth.fractureWorkJoules);
    setDocumentElementNumber(document, "free-surface-crack-excess-release", "%.3f mJ", 1000.0 * growth.excessReleaseJoules);
    setDocumentElementNumber(document, "free-surface-crack-energy-residual", "%+.2e J", growth.energyResidualJoules);
}

} // namespace derivean::application::ui
