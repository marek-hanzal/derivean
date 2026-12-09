#include "free-surface-thermal-load-transfer-inspector/fn/PublishFreeSurfaceThermalLoadTransfer.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cstdio>
#include <string>

namespace derivean::application::ui {
namespace {

using freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer;
constexpr double pascalsPerMegapascal = 1.0e6;

void publishStrip(Rml::ElementDocument& document, const char* identifier, bool weakStrip,
    const std::optional<FreeSurfaceThermalLoadTransfer>& reading) {
    auto* strip = document.GetElementById(identifier);
    if (!strip) return;
    constexpr int sectionCount = static_cast<int>(freeSurfaceLab::channelCellCount);
    if (strip->GetNumChildren() == 0) {
        std::string cells;
        for (int section = 0; section < sectionCount; ++section) cells += "<div class=\"thermal-onset-cell\"></div>";
        strip->SetInnerRML(cells);
    }
    for (int section = 0; section < strip->GetNumChildren(); ++section) {
        auto* cell = strip->GetChild(section);
        const bool connector = section == 0 || section == sectionCount - 1;
        const bool candidate = reading && weakStrip && !connector &&
            std::ranges::binary_search(reading->onset.sectionsAtThreshold, static_cast<std::size_t>(section - 1));
        const bool opened = reading && reading->transfer.weakStripOpens;
        cell->SetClass("thermal-transfer-connector", connector);
        cell->SetClass("thermal-transfer-neighbor", opened && !connector && !weakStrip);
        cell->SetClass("thermal-fracture-cut", candidate && opened);
        cell->SetClass("thermal-onset-hit", candidate && !opened);
    }
}

} // namespace

void publishFreeSurfaceThermalLoadTransfer(Rml::ElementDocument& document,
    const std::optional<FreeSurfaceThermalLoadTransfer>& reading) {
    using namespace freeSurfaceThermalOnset;
    setDocumentElementNumber(document, "thermal-transfer-weak-limit", "Weaker strip · %.0f MPa",
        lowerCoolingTensileStrengthPascals / pascalsPerMegapascal);
    setDocumentElementNumber(document, "thermal-transfer-neighbor-limit", "Neighboring strip · %.0f MPa",
        upperCoolingTensileStrengthPascals / pascalsPerMegapascal);
    publishStrip(document, "thermal-transfer-weak-strip", true, reading);
    publishStrip(document, "thermal-transfer-neighbor-strip", false, reading);

    char status[96] = "Cooling toward first cut";
    char tension[64] = "—";
    char storedEnergy[32] = "—";
    char energy[64] = "—";
    if (reading) {
        const auto& onset = reading->onset;
        const auto& transfer = reading->transfer;
        const char* outcome = "Section held · insufficient release";
        if (transfer.weakStripOpens) {
            outcome = transfer.neighborPeakTensionAfterPascals >= upperCoolingTensileStrengthPascals
                ? "Neighbor reached its limit" : "Neighbor took load and held";
        }
        std::snprintf(status, sizeof(status), "%.2f s · %s", onset.elapsedSeconds, outcome);
        std::snprintf(tension, sizeof(tension), "%.3f → %.3f MPa",
            transfer.neighborPeakTensionBeforePascals / pascalsPerMegapascal,
            transfer.neighborPeakTensionAfterPascals / pascalsPerMegapascal);
        std::snprintf(storedEnergy, sizeof(storedEnergy), "%.3f J", transfer.elasticEnergyAfterJoules);
        std::snprintf(energy, sizeof(energy), "%.3f / %.3f J", transfer.newSurfaceEnergyJoules,
            transfer.unallocatedReleaseJoules);
    }
    setDocumentElementText(document, "thermal-transfer-status", status);
    setDocumentElementText(document, "thermal-transfer-neighbor-tension", tension);
    setDocumentElementText(document, "thermal-transfer-stored-energy", storedEnergy);
    setDocumentElementText(document, "thermal-transfer-energy", energy);
}

} // namespace derivean::application::ui
