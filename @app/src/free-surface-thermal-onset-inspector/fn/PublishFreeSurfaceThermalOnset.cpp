#include "ui/service/DiagnosticHud.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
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

void publishOnsetRow(Rml::ElementDocument& document, const char* eventIdentifier, const char* freeIdentifier,
    const char* stripIdentifier, const std::optional<ThermalFractureOnset>& onset) {
    setDocumentElementText(document, eventIdentifier, onset ? describeOnset(*onset).c_str() : "Pending");
    if (onset) {
        setDocumentElementNumber(document, freeIdentifier, "%.3f MPa", onset->freePeakStressPascals / pascalsPerMegapascal);
    } else {
        setDocumentElementText(document, freeIdentifier, "—");
    }
    if (auto* strip = document.GetElementById(stripIdentifier)) {
        constexpr int count = static_cast<int>(freeSurfaceLab::channelCellCount);
        if (strip->GetNumChildren() == 0) {
            std::string cells;
            for (int section = 0; section < count; ++section) cells += "<div class=\"thermal-onset-cell\"></div>";
            strip->SetInnerRML(cells);
        }
        for (int section = 0; section < strip->GetNumChildren(); ++section) {
            const bool hit = onset && std::ranges::binary_search(onset->sectionsAtThreshold, static_cast<std::size_t>(section));
            strip->GetChild(section)->SetClass("thermal-onset-hit", hit);
        }
    }
}

} // namespace

void DiagnosticHud::publishFreeSurfaceThermalOnset(const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& history) {
    if (!document_) return;
    auto& document = *document_;
    const bool complete = history.lowerStrengthOnset && history.upperStrengthOnset;
    setDocumentElementText(document, "free-surface-thermal-onset-status",
        complete ? "Thresholds reached" : history.hasConnectedSkin ? "Connected skin · cooling" : "Waiting for a connected solid skin");
    setDocumentElementNumber(document, "free-surface-thermal-onset-lower-limit", "Held · %.0f MPa",
        freeSurfaceThermalOnset::lowerCoolingTensileStrengthPascals / pascalsPerMegapascal);
    setDocumentElementNumber(document, "free-surface-thermal-onset-upper-limit", "Held · %.0f MPa",
        freeSurfaceThermalOnset::upperCoolingTensileStrengthPascals / pascalsPerMegapascal);
    publishOnsetRow(document, "free-surface-thermal-onset-lower", "free-surface-thermal-onset-lower-free",
        "free-surface-thermal-onset-lower-strip", history.lowerStrengthOnset);
    publishOnsetRow(document, "free-surface-thermal-onset-upper", "free-surface-thermal-onset-upper-free",
        "free-surface-thermal-onset-upper-strip", history.upperStrengthOnset);
}

} // namespace derivean::application::ui
