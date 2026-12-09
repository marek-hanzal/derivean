#include "free-surface-neighbor-edge-crack-inspector/fn/PublishFreeSurfaceNeighborEdgeCracks.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

void printDepthResult(char (&text)[64], const freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack& trial) {
    constexpr double micrometersPerMeter = 1.0e6;
    const auto& before = trial.before;
    const auto& after = trial.after;
    const double initialDepth = before.initialDepthMeters * micrometersPerMeter;
    if (before.finalDepthMeters > before.initialDepthMeters) {
        std::snprintf(text, sizeof(text), "%.1f → %.1f µm · before rupture",
            initialDepth, before.finalDepthMeters * micrometersPerMeter);
    } else if (after.finalDepthMeters > after.initialDepthMeters) {
        std::snprintf(text, sizeof(text), "%.1f → %.1f µm · at rupture",
            initialDepth, after.finalDepthMeters * micrometersPerMeter);
    } else std::snprintf(text, sizeof(text), "%.1f µm · held", initialDepth);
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
    char critical[64] = "—";
    char forceAndCap[48];
    char toughness[32];
    std::snprintf(toughness, sizeof(toughness), "%.3g MPa√m", toughnessPascalRootMeters / pascalsPerMegapascal);
    if (trials[0] && trials[1]) {
        std::snprintf(forceAndCap, sizeof(forceAndCap), "Held force · %.0f%% fit cap",
            100.0 * simulation::edgeCrackTension::maximumCalibratedCrackDepthFraction);
        status = forceAndCap;
        printDepthResult(shallow, *trials[0]);
        printDepthResult(deep, *trials[1]);
        std::snprintf(intensity, sizeof(intensity), "%.5f → %.5f MPa√m",
            trials[0]->before.initialIntensityPascalRootMeters / pascalsPerMegapascal,
            trials[0]->after.initialIntensityPascalRootMeters / pascalsPerMegapascal);
        if (const auto& criticalDepth = trials[0]->after.criticalDepthMeters) {
            std::snprintf(critical, sizeof(critical), "%.2f µm", *criticalDepth * 1.0e6);
        } else std::snprintf(critical, sizeof(critical), "Beyond fit");
    }
    setDocumentElementText(document, "neighbor-edge-crack-status", status);
    setDocumentElementText(document, "neighbor-edge-crack-shallow", shallow);
    setDocumentElementText(document, "neighbor-edge-crack-deep", deep);
    setDocumentElementText(document, "neighbor-edge-crack-intensity", intensity);
    setDocumentElementText(document, "neighbor-edge-crack-critical", critical);
    setDocumentElementText(document, "neighbor-edge-crack-toughness", toughness);
}

} // namespace derivean::application::ui
