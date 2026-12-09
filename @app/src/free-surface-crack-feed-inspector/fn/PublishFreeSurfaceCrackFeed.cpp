#include "free-surface-crack-feed-inspector/fn/PublishFreeSurfaceCrackFeed.hpp"

#include "free-surface-crack-feed/constant/FreeSurfaceCrackFeedFixture.hpp"
#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"
#include "free-surface-crack-neighbor/fn/EvaluateFreeSurfaceCrackNeighbor.hpp"
#include "free-surface-crack-neighbor-inspector/fn/PublishFreeSurfaceCrackNeighbor.hpp"
#include "free-surface-crack-rupture-inspector/fn/PublishFreeSurfaceCrackRupture.hpp"
#include "free-surface-neighbor-edge-crack-inspector/fn/PublishFreeSurfaceNeighborEdgeCracks.hpp"
#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <optional>

namespace derivean::application::ui {
namespace {

void printCrackFeedLength(char (&output)[24], double meters) {
    if (meters > 0.0 && meters < 1.0e-6) std::snprintf(output, sizeof(output), "%.3g µm", meters * 1.0e6);
    else std::snprintf(output, sizeof(output), "%.3f mm", meters * 1000.0);
}

void printCrackFeedMass(char (&output)[24], double kilograms) {
    if (kilograms >= 0.001) std::snprintf(output, sizeof(output), "%.3f g", kilograms * 1000.0);
    else if (kilograms > 0.0 && kilograms < 1.0e-9) std::snprintf(output, sizeof(output), "%.3g ng", kilograms * 1.0e12);
    else std::snprintf(output, sizeof(output), "%.3f mg", kilograms * 1.0e6);
}

} // namespace

void publishFreeSurfaceCrackFeed(Rml::ElementDocument& document,
    const std::optional<freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer>& captured,
    double elapsedSeconds) {
    using namespace freeSurfaceCrackFeed;
    const char* status = "Waiting for first cut";
    char time[64] = "—";
    char aperture[24] = "—";
    char reach[64] = "—";
    char mass[64] = "—";
    char area[64] = "—";
    char pull[64] = "—";
    std::optional<simulation::crackBridgeRupture::CrackBridgeRupture> rupture;
    freeSurfaceCrackNeighbor::FreeSurfaceCrackNeighbor neighbor;
    std::array<std::optional<freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack>,
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.size()> edgeCracks{};
    bool hasSolidBridge = false;
    if (captured && captured->fillTrial) {
        const double age = std::max(0.0, elapsedSeconds - captured->onset.elapsedSeconds);
        status = "Could not solve feed";
        if (const auto feed = evaluateFreeSurfaceCrackFeed(*captured->fillTrial, age)) {
            if (feed->clearInletApertureMeters <= 0.0) status = "Inlet frozen";
            else if (feed->reachedMeters >= slotLengthMeters) status = "Slot full";
            else if (feed->remainingFeedKilograms <= 0.0) status = "Feed spent";
            else status = "Feeding";
            std::snprintf(time, sizeof(time), "%.3f / %.3f s", age, feed->inletFreezeSeconds);
            char reached[24];
            char delivered[24];
            char remaining[24];
            printCrackFeedLength(aperture, feed->clearInletApertureMeters);
            printCrackFeedLength(reached, feed->reachedMeters);
            printCrackFeedMass(delivered, feed->deliveredKilograms);
            printCrackFeedMass(remaining, feed->remainingFeedKilograms);
            std::snprintf(reach, sizeof(reach), "%s / %g m", reached, slotLengthMeters);
            std::snprintf(mass, sizeof(mass), "%s / %s", delivered, remaining);
            const double bondedArea = feed->bondedAreaSquareMeters;
            hasSolidBridge = bondedArea > 0.0;
            if (hasSolidBridge) {
                edgeCracks = freeSurfaceNeighborEdgeCrack::evaluateFreeSurfaceNeighborEdgeCracks(
                    *captured->fillTrial, bondedArea, captured->transfer.restraint);
                rupture = evaluateFreeSurfaceCrackFeedRupture(*captured->fillTrial, *feed, captured->transfer.restraint);
                if (rupture && rupture->event) neighbor = freeSurfaceCrackNeighbor::evaluateFreeSurfaceCrackNeighbor(
                    *captured->fillTrial, bondedArea, captured->transfer.restraint, *rupture->event);
            }
            if (bondedArea > 0.0 && bondedArea < 1.0e-9) {
                std::snprintf(area, sizeof(area), "%.3g µm²", bondedArea * 1.0e12);
            } else {
                std::snprintf(area, sizeof(area), "%.3f mm²", bondedArea * 1.0e6);
            }
            if (const auto proof = evaluateFreeSurfaceCrackFeedProof(*captured->fillTrial, *feed)) {
                if (bondedArea == 0.0) std::snprintf(pull, sizeof(pull), "0 N · no solid bridge");
                else {
                    const double force = proof->bridgeForceNewtons;
                    const char* outcome = proof->reachedTensileLimit ? "limit reached" : "held";
                    if (force < 1.0) std::snprintf(pull, sizeof(pull), "%.3g mN · %s", force * 1000.0, outcome);
                    else std::snprintf(pull, sizeof(pull), "%.3g N · %s", force, outcome);
                }
            } else std::snprintf(pull, sizeof(pull), "Could not solve pull");
        }
    }
    setDocumentElementText(document, "crack-feed-status", status);
    setDocumentElementText(document, "crack-feed-time", time);
    setDocumentElementText(document, "crack-feed-aperture", aperture);
    setDocumentElementText(document, "crack-feed-reach", reach);
    setDocumentElementText(document, "crack-feed-mass", mass);
    setDocumentElementText(document, "crack-feed-bonded-area", area);
    setDocumentElementText(document, "crack-feed-local-pull", pull);
    publishFreeSurfaceCrackRupture(document, rupture, hasSolidBridge);
    const bool bridgeRuptured = rupture && rupture->event.has_value();
    publishFreeSurfaceCrackNeighbor(document, neighbor, bridgeRuptured);
    publishFreeSurfaceNeighborEdgeCracks(document, edgeCracks, hasSolidBridge);
}

} // namespace derivean::application::ui
