#include "free-surface-crack-neighbor-inspector/fn/PublishFreeSurfaceCrackNeighbor.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

const char* describeNeighborOutcome(simulation::crackNeighborOpening::CrackNeighborOutcome outcome, const char* unavailable) {
    using simulation::crackNeighborOpening::CrackNeighborOutcome;
    switch (outcome) {
    case CrackNeighborOutcome::Held: return "Held";
    case CrackNeighborOutcome::AlreadyCritical: return "Already critical";
    case CrackNeighborOutcome::OpenedAtBridgeRupture: return "Opened at rupture";
    }
    return unavailable;
}

} // namespace

void publishFreeSurfaceCrackNeighbor(Rml::ElementDocument& document,
    const freeSurfaceCrackNeighbor::FreeSurfaceCrackNeighbor& reading, bool bridgeRuptured) {
    const char* pending = bridgeRuptured ? "Could not solve" : "Waiting for bridge rupture";
    const char* status = pending;
    const char* prestressedStatus = pending;
    char available[64] = "—";
    char required[64] = "—";
    char ligament[64] = "—";
    if (const auto& control = reading.control) {
        status = describeNeighborOutcome(control->outcome, pending);
        std::snprintf(available, sizeof(available), "%.3g → %.3g nJ",
            control->availableBeforeJoules * 1.0e9, control->availableAfterJoules * 1.0e9);
        if (control->separationCostJoules >= 1.0e-3) {
            std::snprintf(required, sizeof(required), "%.3g mJ", control->separationCostJoules * 1000.0);
        } else {
            std::snprintf(required, sizeof(required), "%.3g nJ", control->separationCostJoules * 1.0e9);
        }
        const double maximumArea = control->maximumLigamentAreaSquareMeters;
        if (maximumArea >= 1.0e-8) std::snprintf(ligament, sizeof(ligament), "%.3g mm²", maximumArea * 1.0e6);
        else std::snprintf(ligament, sizeof(ligament), "%.3g µm²", maximumArea * 1.0e12);
    }
    char force[64] = "—";
    char tension[64] = "—";
    char limit[64] = "—";
    char stored[64] = "—";
    if (const auto& prestressed = reading.prestressed) {
        prestressedStatus = describeNeighborOutcome(prestressed->opening.outcome, pending);
        std::snprintf(force, sizeof(force), "%.3g kN", prestressed->placementForceNewtons * 1.0e-3);
        std::snprintf(tension, sizeof(tension), "%.3f MPa / +%.3g kPa",
            prestressed->peakTensionBeforePascals * 1.0e-6, prestressed->peakTensionIncreasePascals * 1.0e-3);
        std::snprintf(limit, sizeof(limit), "%.3g MPa", prestressed->tensileLimitPascals * 1.0e-6);
        std::snprintf(stored, sizeof(stored), "%.4g → %.4g J",
            prestressed->opening.availableBeforeJoules, prestressed->opening.availableAfterJoules);
    }
    setDocumentElementText(document, "crack-neighbor-status", status);
    setDocumentElementText(document, "crack-neighbor-available", available);
    setDocumentElementText(document, "crack-neighbor-required", required);
    setDocumentElementText(document, "crack-neighbor-ligament", ligament);
    setDocumentElementText(document, "crack-neighbor-prestress-status", prestressedStatus);
    setDocumentElementText(document, "crack-neighbor-prestress-force", force);
    setDocumentElementText(document, "crack-neighbor-prestress-tension", tension);
    setDocumentElementText(document, "crack-neighbor-prestress-limit", limit);
    setDocumentElementText(document, "crack-neighbor-prestress-energy", stored);
}

} // namespace derivean::application::ui
