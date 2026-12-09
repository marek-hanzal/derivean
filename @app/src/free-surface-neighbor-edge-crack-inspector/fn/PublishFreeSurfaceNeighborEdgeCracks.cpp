#include "free-surface-neighbor-edge-crack-inspector/fn/PublishFreeSurfaceNeighborEdgeCracks.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

using TipStatus = simulation::edgeCrackTension::RestrainedTensileEdgeCrackResponse::Status;
using BridgeStatus = simulation::crackTipBridgeTransfer::CrackTipBridgeTransfer::Status;

void printDepthResult(char (&text)[64], const freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack& trial) {
    if (!trial.transfer.neighborAfter) {
        std::snprintf(text, sizeof(text), "%s", trial.transfer.status == BridgeStatus::BeforePlacement ?
            "Limit before placement" : "Bridge held during pull");
        return;
    }

    constexpr double micrometersPerMeter = 1.0e6;
    const auto& before = trial.before;
    const auto& after = *trial.transfer.neighborAfter;
    const double initialDepth = before.initialDepthMeters * micrometersPerMeter;
    const double carriedDepth = before.finalDepthMeters * micrometersPerMeter;
    const double landedDepth = after.finalDepthMeters * micrometersPerMeter;
    if (after.finalDepthMeters > after.initialDepthMeters) {
        std::snprintf(text, sizeof(text), "%.1f → %.1f → %.1f µm%s", initialDepth, carriedDepth, landedDepth,
            after.status == TipStatus::FitLimit ? " · fit cap" : "");
    } else if (before.finalDepthMeters > before.initialDepthMeters) {
        std::snprintf(text, sizeof(text), "%.1f → %.1f µm · %s", initialDepth, carriedDepth,
            before.status == TipStatus::FitLimit ? "cap before rupture" : "grew before rupture");
    } else {
        std::snprintf(text, sizeof(text), "%.1f µm · held", initialDepth);
    }
}

void printBridgeJump(char (&text)[48], const freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack& trial) {
    if (trial.transfer.status == BridgeStatus::Ruptured) {
        std::snprintf(text, sizeof(text), "%+.3f mN", trial.transfer.unloading.neighborForceIncreaseNewtons * 1000.0);
    }
}

} // namespace

void publishFreeSurfaceNeighborEdgeCracks(Rml::ElementDocument& document,
    const std::array<std::optional<freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack>,
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.size()>& trials, bool hasSolidBridge) {
    using namespace freeSurfaceNeighborEdgeCrack;
    constexpr double pascalsPerMegapascal = 1.0e6;
    const char* status = hasSolidBridge ? "Could not solve" : "Waiting for solid bridge";
    char shallow[64] = "—";
    char deep[64] = "—";
    char shallowJump[48] = "—";
    char deepJump[48] = "—";
    char toughness[32];
    std::snprintf(toughness, sizeof(toughness), "%.3g MPa√m", toughnessPascalRootMeters / pascalsPerMegapascal);
    if (trials[0] && trials[1]) {
        status = trials[0]->transfer.neighborAfter || trials[1]->transfer.neighborAfter ?
            "Depth carried into rupture" : "Bridge limit comparison";
        printDepthResult(shallow, *trials[0]);
        printDepthResult(deep, *trials[1]);
        printBridgeJump(shallowJump, *trials[0]);
        printBridgeJump(deepJump, *trials[1]);
    }
    setDocumentElementText(document, "neighbor-edge-crack-status", status);
    setDocumentElementText(document, "neighbor-edge-crack-shallow", shallow);
    setDocumentElementText(document, "neighbor-edge-crack-deep", deep);
    setDocumentElementText(document, "neighbor-edge-crack-shallow-jump", shallowJump);
    setDocumentElementText(document, "neighbor-edge-crack-deep-jump", deepJump);
    setDocumentElementText(document, "neighbor-edge-crack-toughness", toughness);
}

} // namespace derivean::application::ui
