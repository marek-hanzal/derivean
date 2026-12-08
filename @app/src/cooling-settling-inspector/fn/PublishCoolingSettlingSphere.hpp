#pragma once

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::application::ui {

class DiagnosticHud;
class CoolingSettlingPreviewWorker;

[[nodiscard]] bool publishCoolingSettlingSphere(DiagnosticHud& inspector, double elapsedSeconds);

[[nodiscard]] bool updateCoolingSettlingPreview(DiagnosticHud& inspector, CoolingSettlingPreviewWorker& worker,
    const engine::world::SimulationWorldState& worldState, bool timeChanged);

} // namespace derivean::application::ui
