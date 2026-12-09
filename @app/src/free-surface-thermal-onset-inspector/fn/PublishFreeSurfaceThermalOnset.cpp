#include "ui/service/DiagnosticHud.hpp"
#include "live-cooling-lid-inspector/fn/PublishLiveCoolingLid.hpp"

#include "free-surface-crack-bridge-inspector/fn/PublishFreeSurfaceCrackBridge.hpp"
#include "free-surface-crack-feed-inspector/fn/PublishFreeSurfaceCrackFeed.hpp"
#include "free-surface-crack-fill-inspector/fn/PublishFreeSurfaceCrackFill.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-load-transfer-inspector/fn/PublishFreeSurfaceThermalLoadTransfer.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cstdio>
#include <string>

namespace derivean::application::ui {
namespace {

using simulation::thermalFractureOnset::ThermalFractureOnset;
using freeSurfaceThermalOnset::FreeSurfaceThermalFailure;
constexpr double pascalsPerMegapascal = 1.0e6;

[[nodiscard]] std::string describeOnset(const ThermalFractureOnset& onset) {
    using namespace freeSurfaceLab;
    char time[24];
    std::snprintf(time, sizeof(time), "%.2f s", onset.elapsedSeconds);
    std::string result = time;
    const auto& candidates = onset.sectionsAtThreshold;
    if (candidates.size() > 2) {
        return result + " · " + std::to_string(candidates.size()) + "/" + std::to_string(channelCellCount) + " sections";
    }

    for (std::size_t section = 0; section < candidates.size(); ++section) {
        const double westOffset = (static_cast<double>(candidates[section]) + 0.5) * channelGeometry.cellLengthMeters;
        char position[24];
        std::snprintf(position, sizeof(position), "%.1f", westOffset);
        result += section == 0 ? " · " : "/";
        result += position;
    }
    return result + " m";
}

void publishFailureRow(Rml::ElementDocument& document, const char* eventIdentifier, const char* tensionIdentifier,
    const char* energyIdentifier, const char* stripIdentifier, const std::optional<FreeSurfaceThermalFailure>& failure) {
    std::string event = "Pending";
    char tension[64] = "—";
    char energy[64] = "—";
    if (failure) {
        const auto& [onset, release] = *failure;
        event = describeOnset(onset);
        std::snprintf(tension, sizeof(tension), "%.3f → %.3f MPa",
            onset.heldPeakStressPascals / pascalsPerMegapascal, release.peakTensionAfterPascals / pascalsPerMegapascal);
        std::snprintf(energy, sizeof(energy), "%.3f / %.3f J", release.newSurfaceEnergyJoules,
            release.unallocatedReleaseJoules);
    }
    setDocumentElementText(document, eventIdentifier, event.c_str());
    setDocumentElementText(document, tensionIdentifier, tension);
    setDocumentElementText(document, energyIdentifier, energy);
    if (auto* strip = document.GetElementById(stripIdentifier)) {
        constexpr int count = static_cast<int>(freeSurfaceLab::channelCellCount);
        if (strip->GetNumChildren() == 0) {
            std::string cells;
            for (int section = 0; section < count; ++section) cells += "<div class=\"thermal-onset-cell\"></div>";
            strip->SetInnerRML(cells);
        }
        for (int section = 0; section < strip->GetNumChildren(); ++section) {
            const bool hit = failure &&
                std::ranges::binary_search(failure->onset.sectionsAtThreshold, static_cast<std::size_t>(section));
            const bool opened = hit && failure->release.openedThroughSkin;
            auto* cell = strip->GetChild(section);
            cell->SetClass("thermal-onset-hit", hit && !opened);
            cell->SetClass("thermal-fracture-cut", opened);
        }
    }
}

} // namespace

void DiagnosticHud::publishFreeSurfaceThermalOnset(const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& history,
    const simulation::liveCoolingLid::LiveCoolingLidState& liveLid, double elapsedSeconds) {
    if (!document_) return;
    auto& document = *document_;
    publishLiveCoolingLid(document, liveLid);
    const auto& lower = history.lowerStrengthFailure;
    const auto& upper = history.upperStrengthFailure;
    const char* status = history.hasConnectedSkin ? "Connected skin · cooling" : "Waiting for a connected solid skin";
    if (lower && upper) {
        const auto opened = static_cast<int>(lower->release.openedThroughSkin) +
            static_cast<int>(upper->release.openedThroughSkin);
        status = opened == 2 ? "Through-cuts · axial tension released in both trials"
            : opened == 1 ? "Through-cuts in one trial" : "Thresholds reached · skin held in both trials";
    } else if (lower || upper) {
        const auto& first = lower ? *lower : *upper;
        status = first.release.openedThroughSkin ? "First trial released · second trial cooling"
            : "First trial held · second trial cooling";
    }
    setDocumentElementText(document, "free-surface-thermal-onset-status", status);
    setDocumentElementNumber(document, "free-surface-thermal-onset-lower-limit", "Held · %.0f MPa",
        freeSurfaceThermalOnset::lowerCoolingTensileStrengthPascals / pascalsPerMegapascal);
    setDocumentElementNumber(document, "free-surface-thermal-onset-upper-limit", "Held · %.0f MPa",
        freeSurfaceThermalOnset::upperCoolingTensileStrengthPascals / pascalsPerMegapascal);
    publishFailureRow(document, "free-surface-thermal-onset-lower", "free-surface-thermal-onset-lower-tension",
        "free-surface-thermal-onset-lower-energy", "free-surface-thermal-onset-lower-strip", lower);
    publishFailureRow(document, "free-surface-thermal-onset-upper", "free-surface-thermal-onset-upper-tension",
        "free-surface-thermal-onset-upper-energy", "free-surface-thermal-onset-upper-strip", upper);
    publishFreeSurfaceThermalLoadTransfer(document, history.connectedStripTransfer);
    publishFreeSurfaceCrackBridge(document, history.connectedStripTransfer);
    publishFreeSurfaceCrackFill(document, history.connectedStripTransfer, elapsedSeconds);
    publishFreeSurfaceCrackFeed(document, history.connectedStripTransfer, elapsedSeconds);
    if (freeSurfaceCrackContactControls_) {
        const auto& transfer = history.connectedStripTransfer;
        freeSurfaceCrackContactControls_->setReference(transfer ? &transfer->transfer : nullptr);
    }
}

} // namespace derivean::application::ui
