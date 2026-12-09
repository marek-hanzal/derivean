#include "free-surface-neighbor-edge-crack-inspector/fn/PublishFreeSurfaceNeighborEdgeCracks.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

using Status = simulation::edgeCrackTension::RestrainedTensileEdgeCrackResponse::Status;

void printDepthResult(char (&text)[64], const freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack& trial) {
    constexpr double micrometersPerMeter = 1.0e6;
    const auto& before = trial.before;
    const auto& after = trial.after;
    const double initialDepth = before.initialDepthMeters * micrometersPerMeter;
    const bool growsBefore = before.status != Status::Held;
    const auto& driven = growsBefore ? before : after;
    if (driven.status == Status::Held) {
        std::snprintf(text, sizeof(text), "%.1f µm · held", initialDepth);
        return;
    }
    std::snprintf(text, sizeof(text), "%.1f → %.1f µm · %s %s", initialDepth,
        driven.finalDepthMeters * micrometersPerMeter, driven.status == Status::Arrested ? "arrested" : "cap",
        growsBefore ? "before rupture" : "at rupture");
}

} // namespace

void publishFreeSurfaceNeighborEdgeCracks(Rml::ElementDocument& document,
    const std::array<std::optional<freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack>,
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.size()>& trials, bool bridgeRuptured) {
    using namespace freeSurfaceNeighborEdgeCrack;
    constexpr double pascalsPerMegapascal = 1.0e6;
    const char* status = bridgeRuptured ? "Could not solve" : "Waiting for bridge rupture";
    char shallow[64] = "—";
    char deep[64] = "—";
    char intensity[64] = "—";
    char unloading[64] = "—";
    char forceAndCap[48];
    char toughness[32];
    std::snprintf(toughness, sizeof(toughness), "%.3g MPa√m", toughnessPascalRootMeters / pascalsPerMegapascal);
    if (trials[0] && trials[1]) {
        std::snprintf(forceAndCap, sizeof(forceAndCap), "Fixed ends · %.0f%% fit cap",
            100.0 * simulation::edgeCrackTension::maximumCalibratedCrackDepthFraction);
        status = forceAndCap;
        printDepthResult(shallow, *trials[0]);
        printDepthResult(deep, *trials[1]);
        std::snprintf(intensity, sizeof(intensity), "%.5f → %.5f MPa√m",
            trials[0]->before.initialIntensityPascalRootMeters / pascalsPerMegapascal,
            trials[0]->after.initialIntensityPascalRootMeters / pascalsPerMegapascal);
        const auto& deepTrial = *trials[1];
        const auto& driven = deepTrial.before.status != Status::Held ? deepTrial.before : deepTrial.after;
        std::snprintf(unloading, sizeof(unloading), "%.3f kN · −%.1f mN",
            driven.initialOpeningForceNewtons / 1000.0, driven.forceDropNewtons * 1000.0);
    }
    setDocumentElementText(document, "neighbor-edge-crack-status", status);
    setDocumentElementText(document, "neighbor-edge-crack-shallow", shallow);
    setDocumentElementText(document, "neighbor-edge-crack-deep", deep);
    setDocumentElementText(document, "neighbor-edge-crack-intensity", intensity);
    setDocumentElementText(document, "neighbor-edge-crack-unloading", unloading);
    setDocumentElementText(document, "neighbor-edge-crack-toughness", toughness);
}

} // namespace derivean::application::ui
