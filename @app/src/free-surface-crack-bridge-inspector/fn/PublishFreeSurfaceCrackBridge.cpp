#include "free-surface-crack-bridge-inspector/fn/PublishFreeSurfaceCrackBridge.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <cstdio>

namespace derivean::application::ui {

void publishFreeSurfaceCrackBridge(Rml::ElementDocument& document,
    const std::optional<freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer>& captured) {
    using simulation::crackBridgeTension::annealedGlassBridgeTensileStrengthPascals;
    const char* status = "Waiting for first cut";
    char unbonded[64] = "—";
    char bridged[64] = "—";
    char stress[64] = "—";
    char work[64] = "—";
    if (captured) {
        status = captured->transfer.weakStripOpens ? "Could not solve pull" : "No cut opened";
        if (const auto& trial = captured->annealedBridgeTrial) {
            const auto& restraint = captured->transfer.restraint;
            // If the bridge reaches its limit, compare the dry result at that same displacement.
            const auto dry = simulation::unilateralStripContact::evaluateUnilateralStripContact(
                restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter,
                trial->testedEndDisplacementMeters);
            if (dry) {
                status = trial->reachedTensileLimit ? "Reached bridge limit" : "Bridge held";
                std::snprintf(unbonded, sizeof(unbonded), "0.000 kN · %.3f mm", dry->totalGapMeters * 1000.0);
                std::snprintf(bridged, sizeof(bridged), "%.3f kN · %.3f µm",
                    trial->bridgeForceNewtons / 1000.0, trial->bridgeExtensionMeters * 1.0e6);
                std::snprintf(stress, sizeof(stress), "%.3f / %.0f MPa",
                    trial->peakBridgeStressPascals / 1.0e6, annealedGlassBridgeTensileStrengthPascals / 1.0e6);
                std::snprintf(work, sizeof(work), "%.3f / %.3f J", trial->externalWorkJoules, trial->elasticEnergyJoules);
            }
        }
    }
    setDocumentElementText(document, "crack-bridge-status", status);
    setDocumentElementText(document, "crack-bridge-dry", unbonded);
    setDocumentElementText(document, "crack-bridge-annealed", bridged);
    setDocumentElementText(document, "crack-bridge-stress", stress);
    setDocumentElementText(document, "crack-bridge-work", work);
}

} // namespace derivean::application::ui
