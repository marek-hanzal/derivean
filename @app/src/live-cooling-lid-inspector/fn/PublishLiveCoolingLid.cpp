#include "live-cooling-lid-inspector/fn/PublishLiveCoolingLid.hpp"

#include "live-cooling-lid/fn/AdvanceLiveCoolingLid.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

void publishBond(Rml::ElementDocument& document, const char* elementIdentifier,
    std::optional<double> failureAge, double forceNewtons, bool connected) {
    char text[48] = "—";
    if (failureAge) std::snprintf(text, sizeof(text), "Broken at %.3f s", *failureAge);
    else if (connected) std::snprintf(text, sizeof(text), "%.4g N", forceNewtons);
    setDocumentElementText(document, elementIdentifier, text);
}

} // namespace

void publishLiveCoolingLid(Rml::ElementDocument& document, const simulation::liveCoolingLid::LiveCoolingLidState& state) {
    const auto& bonds = state.bonds;
    setDocumentElementText(document, "live-lid-status",
        state.connected ? "Solid skin present" : state.cutSection ? "Unloaded skin" : "Waiting for solid skin");
    publishBond(document, "live-lid-flawed-bond", bonds.failureAgeSeconds[0], bonds.supportForceNewtons[0], state.connected);
    publishBond(document, "live-lid-neighbor-bond", bonds.failureAgeSeconds[1], bonds.supportForceNewtons[1], state.connected);
    char heldControl[32] = "—";
    if (state.connected) std::snprintf(heldControl, sizeof(heldControl), "%.4g N", state.intactNeighborForceNewtons);
    setDocumentElementText(document, "live-lid-held-neighbor", heldControl);
    char energy[56] = "—";
    if (state.cutSection) std::snprintf(energy, sizeof(energy), "%.3g / %.3g J",
        bonds.fractureWorkJoules, bonds.releasedMechanicalEnergyJoules);
    setDocumentElementText(document, "live-lid-energy", energy);
}

} // namespace derivean::application::ui
