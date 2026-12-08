#include "planet/fn/AtmosphereTracerMacroGuard.hpp"

namespace derivean::render::simulation {

bool hasActiveAirborneOrPendingAtmosphereTracer(
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> tracerCellStates
) noexcept {
    for (const engine::gpu::GpuPlanetAtmosphereTracerCellState& cellState : tracerCellStates) {
        const double lowerSuspendedMass =
            static_cast<double>(cellState.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cellState.lowerLayerSuspendedTracerMassKilogramsPerSquareMeterLow);
        const double upperSuspendedMass =
            static_cast<double>(cellState.upperLayerSuspendedTracerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cellState.upperLayerSuspendedTracerMassKilogramsPerSquareMeterLow);
        const float pendingLowerSourceMass = cellState.pendingLowerLayerTracerSourceMassKilogramsPerSquareMeter;
        const float pendingUpperSourceMass = cellState.pendingUpperLayerTracerSourceMassKilogramsPerSquareMeter;
        if (!(lowerSuspendedMass <= 0.0) ||
            !(upperSuspendedMass <= 0.0) ||
            !(pendingLowerSourceMass <= 0.0f) ||
            !(pendingUpperSourceMass <= 0.0f)) {
            return true;
        }
    }
    return false;
}

bool shouldBlockMacroRadiativeJumpForActiveAtmosphereTracer(
    const GpuSimulationResources& resources,
    const derivean::simulation::pipeline::SimulationPlanToggleState& toggleState
) noexcept {
    return toggleState.enablePlanetaryAtmosphere &&
           toggleState.enableAtmosphericDynamics &&
           toggleState.enableAtmosphericTracerTransport &&
           resources.hasActiveAirborneOrPendingAtmosphereTracer;
}

void synchronizeActiveAtmosphereTracerFlagAfterReadback(
    GpuSimulationResources& resources,
    bool readbackHasActiveAirborneOrPendingTracer,
    bool isBlockingReadback
) noexcept {
    if (isBlockingReadback) {
        resources.hasActiveAirborneOrPendingAtmosphereTracer = readbackHasActiveAirborneOrPendingTracer;
        resources.preRecordHasActiveAirborneOrPendingAtmosphereTracer = readbackHasActiveAirborneOrPendingTracer;
        return;
    }
    if (resources.pendingFrameSubmission.recordedPlanetReset) {
        return;
    }
    if (resources.activeRecordingCommandBuffer == nullptr) {
        resources.hasActiveAirborneOrPendingAtmosphereTracer = readbackHasActiveAirborneOrPendingTracer;
    } else if (readbackHasActiveAirborneOrPendingTracer) {
        resources.hasActiveAirborneOrPendingAtmosphereTracer = true;
    }
}

} // namespace derivean::render::simulation
