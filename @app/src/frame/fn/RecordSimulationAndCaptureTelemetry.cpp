#include "frame/fn/RecordSimulationAndCaptureTelemetry.hpp"

#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "camera/type/CameraRay.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "globe/type/GlobeRaycastHit.hpp"

namespace derivean::application::frame {

engine::world::FrameDiagnosticReport recordSimulationAndCaptureTelemetry(
    SDL_GPUCommandBuffer* commandBuffer,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    float swapchainAspectRatio,
    const glm::vec2& normalizedPointer,
    double frameDeltaSeconds,
    double framesPerSecond,
    double previousFramePreparationAndSubmissionMilliseconds,
    bool requestPlanetSnapshot,
    const engine::globe::GlobeRaycastHit& orbitalGlobeHit
) {
    const bool orbitalWarpPending = engine::world::hasActiveOrbitalTimeWarpWork(worldState);
    const engine::camera::CameraRay crosshairRay =
        engine::player::resolveSurfaceProbeRayForFrame(worldState, swapchainAspectRatio);

    const bool simulationReady = simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    const bool singleStepRequested = worldState.pendingSingleStepCount > 0U;
    const std::uint32_t fixedMicroStepCount = simulationReady && !orbitalWarpPending
        ? engine::world::consumeDeterministicMicroStepCount(worldState)
        : 0U;

    if (simulationReady && orbitalWarpPending) {
        simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, frameDeltaSeconds, 32U);
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            0.0,
            crosshairRay.origin,
            crosshairRay.directionUnit,
            requestPlanetSnapshot
        );
    } else if (fixedMicroStepCount == 0U) {
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            0.0,
            crosshairRay.origin,
            crosshairRay.directionUnit,
            requestPlanetSnapshot
        );
    } else {
        for (std::uint32_t microStep = 0U; microStep < fixedMicroStepCount; ++microStep) {
            engine::world::advanceWorldSimulationClock(worldState, engine::world::kCanonicalMicroStepSeconds);
            worldState.completedSimulationSteps += 1ULL;
            const bool isLastMicroStep = (microStep + 1U == fixedMicroStepCount);
            if (!simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    engine::world::kCanonicalMicroStepSeconds,
                    crosshairRay.origin,
                    crosshairRay.directionUnit,
                    isLastMicroStep && requestPlanetSnapshot
                )) {
                if (singleStepRequested) {
                    ++worldState.pendingSingleStepCount;
                } else {
                    worldState.microStepAccumulatorSeconds +=
                        (fixedMicroStepCount - microStep) * engine::world::kCanonicalMicroStepSeconds;
                }
                break;
            }
        }
    }

    return engine::world::buildFrameDiagnosticReport(
        worldState,
        simulationEngine.latestProbeResult(),
        swapchainAspectRatio,
        normalizedPointer.x,
        normalizedPointer.y,
        framesPerSecond,
        previousFramePreparationAndSubmissionMilliseconds,
        orbitalGlobeHit
    );
}

} // namespace derivean::application::frame
