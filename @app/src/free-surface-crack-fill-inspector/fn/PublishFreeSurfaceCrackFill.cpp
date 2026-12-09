#include "free-surface-crack-fill-inspector/fn/PublishFreeSurfaceCrackFill.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"
#include "crack-fill-cooling/fn/EvaluateCrackFillCooling.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {
namespace {

using freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer;
using simulation::crackFillCooling::CrackFillCooling;

const char* describeProof(char (&output)[64], const CrackFillCooling& fill, const FreeSurfaceThermalLoadTransfer& captured) {
    if (std::ranges::any_of(fill.bondedAreasSquareMeters, [](double area) { return area <= 0.0; })) return "No tensile path";
    using namespace simulation::crackBridgeTension;
    const auto& restraint = captured.transfer.restraint;
    const auto proof = evaluateCrackBridgeTension(
        restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter,
        fill.bondedAreasSquareMeters, annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter,
        annealedGlassBridgeTensileStrengthPascals, captured.fillTrial->proofDisplacementMeters);
    if (!proof) return "Could not solve pull";
    std::snprintf(output, sizeof(output), "%.3f kN · %s", proof->bridgeForceNewtons / 1000.0,
        proof->reachedTensileLimit ? "limit reached" : "held");
    return output;
}

} // namespace

void publishFreeSurfaceCrackFill(Rml::ElementDocument& document,
    const std::optional<FreeSurfaceThermalLoadTransfer>& captured, double elapsedSeconds) {
    const char* status = "Waiting for first cut";
    char mass[64] = "—";
    char heat[64] = "—";
    char time[64] = "—";
    char limitedProof[64];
    char fullProof[64];
    const char* limitedResult = "—";
    const char* fullResult = "—";
    if (captured && captured->fillTrial) {
        const auto& trial = *captured->fillTrial;
        const double age = std::max(0.0, elapsedSeconds - captured->onset.elapsedSeconds);
        using simulation::crackFillCooling::evaluateCrackFillCooling;
        const auto full = evaluateCrackFillCooling(trial.faces, trial.apertureMeters, trial.capacityKilograms, age,
            freeSurfaceLab::columnProperties);
        // A supply contrast chosen to bracket the previous proof load, not a material constant.
        const auto limited = evaluateCrackFillCooling(trial.faces, trial.apertureMeters, trial.capacityKilograms / 8.0, age,
            freeSurfaceLab::columnProperties);
        status = "Could not solve fill";
        if (full && limited) {
            status = age < full->lastFreezeSeconds ? "Freezing" : "Solid";
            std::snprintf(time, sizeof(time), "%.3f / %.3f s", age, full->lastFreezeSeconds);
            std::snprintf(mass, sizeof(mass), "%.3f / %.3f g",
                full->solidMassKilograms * 1000.0, full->liquidMassKilograms * 1000.0);
            std::snprintf(heat, sizeof(heat), "%.3f kJ", full->heatToWallsJoules / 1000.0);
            limitedResult = describeProof(limitedProof, *limited, *captured);
            fullResult = describeProof(fullProof, *full, *captured);
        }
    }
    setDocumentElementText(document, "crack-fill-status", status);
    setDocumentElementText(document, "crack-fill-time", time);
    setDocumentElementText(document, "crack-fill-mass", mass);
    setDocumentElementText(document, "crack-fill-heat", heat);
    setDocumentElementText(document, "crack-fill-limited", limitedResult);
    setDocumentElementText(document, "crack-fill-full", fullResult);
}

} // namespace derivean::application::ui
