#include "cooling-settling-inspector/fn/PublishCoolingSettlingSphere.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "cooling-settling-inspector/service/CoolingSettlingPreviewWorker.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::ui {

void DiagnosticHud::setCoolingSettlingPending(bool pending) {
    if (document_ != nullptr) {
        setDocumentElementText(*document_, "coupled-sphere-pending", pending ? "Calculating time jump…" : "");
    }
}

bool publishCoolingSettlingSphere(DiagnosticHud& inspector, double elapsedSeconds) {
    const auto state = computeCoolingSettlingPreview(elapsedSeconds);
    if (!state) {
        return false;
    }
    inspector.updateCoolingSettlingSphere(*state);
    return true;
}

bool updateCoolingSettlingPreview(DiagnosticHud& inspector, CoolingSettlingPreviewWorker& worker,
    const engine::world::SimulationWorldState& worldState, bool timeChanged) {
    if (timeChanged) {
        worker.request(worldState.elapsedSimulationSeconds);
        inspector.setCoolingSettlingPending(true);
    }
    const auto result = worker.takeReady();
    if (!result || result->elapsedSeconds != worldState.elapsedSimulationSeconds) {
        return true;
    }
    inspector.setCoolingSettlingPending(false);
    if (!result->state) {
        return false;
    }
    inspector.updateTelemetry({
        .isSimulationPaused = worldState.isSimulationPaused,
        .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
    });
    inspector.updateCoolingSettlingSphere(*result->state);
    return true;
}

} // namespace derivean::application::ui
