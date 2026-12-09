#include "free-surface-crack-neighbor-inspector/fn/PublishFreeSurfaceCrackNeighbor.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

void publishFreeSurfaceCrackNeighbor(Rml::ElementDocument& document,
    const std::optional<simulation::crackNeighborOpening::CrackNeighborOpening>& reading, bool bridgeRuptured) {
    using simulation::crackNeighborOpening::CrackNeighborOutcome;
    const char* status = bridgeRuptured ? "Could not solve" : "Waiting for bridge rupture";
    char available[64] = "—";
    char required[64] = "—";
    char ligament[64] = "—";
    if (reading) {
        switch (reading->outcome) {
        case CrackNeighborOutcome::Held: status = "Held"; break;
        case CrackNeighborOutcome::AlreadyCritical: status = "Already critical"; break;
        case CrackNeighborOutcome::OpenedAtBridgeRupture: status = "Opened at rupture"; break;
        }
        std::snprintf(available, sizeof(available), "%.3g → %.3g nJ",
            reading->availableBeforeJoules * 1.0e9, reading->availableAfterJoules * 1.0e9);
        if (reading->separationCostJoules >= 1.0e-3) {
            std::snprintf(required, sizeof(required), "%.3g mJ", reading->separationCostJoules * 1000.0);
        } else {
            std::snprintf(required, sizeof(required), "%.3g nJ", reading->separationCostJoules * 1.0e9);
        }
        const double maximumArea = reading->maximumLigamentAreaSquareMeters;
        if (maximumArea >= 1.0e-8) std::snprintf(ligament, sizeof(ligament), "%.3g mm²", maximumArea * 1.0e6);
        else std::snprintf(ligament, sizeof(ligament), "%.3g µm²", maximumArea * 1.0e12);
    }
    setDocumentElementText(document, "crack-neighbor-status", status);
    setDocumentElementText(document, "crack-neighbor-available", available);
    setDocumentElementText(document, "crack-neighbor-required", required);
    setDocumentElementText(document, "crack-neighbor-ligament", ligament);
}

} // namespace derivean::application::ui
