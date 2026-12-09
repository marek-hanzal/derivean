#include "free-surface-crack-rupture-inspector/fn/PublishFreeSurfaceCrackRupture.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

void publishFreeSurfaceCrackRupture(Rml::ElementDocument& document,
    const std::optional<simulation::crackBridgeRupture::CrackBridgeRupture>& reading, bool hasSolidBridge) {
    const char* status = hasSolidBridge ? "Could not solve pull" : "Waiting for solid fill";
    char bridge[64] = "—";
    char intact[64] = "—";
    char opening[64] = "—";
    char energy[64] = "—";
    if (reading) {
        status = "Bridge held";
        if (const auto& event = reading->event) {
            status = "Bridge broke";
            std::snprintf(bridge, sizeof(bridge), "%.3g → 0 N", event->bridgeForceBeforeNewtons);
            std::snprintf(intact, sizeof(intact), "%.3g → %.3g N", event->intactForceBeforeNewtons,
                event->intactForceBeforeNewtons + event->intactForceIncreaseNewtons);
            std::snprintf(opening, sizeof(opening), "%.3g → %.3g nm", event->additionalOpeningBeforeMeters * 1.0e9,
                (event->additionalOpeningBeforeMeters + event->openingIncreaseMeters) * 1.0e9);
            std::snprintf(energy, sizeof(energy), "%.3g / %.3g nJ",
                event->separationWorkJoules * 1.0e9, event->excessReleaseJoules * 1.0e9);
        } else {
            std::snprintf(bridge, sizeof(bridge), "%.3g N", reading->bridgeForceNewtons);
            std::snprintf(intact, sizeof(intact), "%.3g N", reading->intactForceNewtons);
            std::snprintf(opening, sizeof(opening), "%.3g nm", reading->additionalOpeningMeters * 1.0e9);
        }
    }
    setDocumentElementText(document, "crack-rupture-status", status);
    setDocumentElementText(document, "crack-rupture-bridge-force", bridge);
    setDocumentElementText(document, "crack-rupture-intact-force", intact);
    setDocumentElementText(document, "crack-rupture-opening", opening);
    setDocumentElementText(document, "crack-rupture-energy", energy);
}

} // namespace derivean::application::ui
