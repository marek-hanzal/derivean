#pragma once

#include "globe/type/GlobeRaycastHit.hpp"

#include <glm/vec2.hpp>

struct SDL_GPUCommandBuffer;

namespace derivean::engine::world {
struct FrameDiagnosticReport;
struct SimulationWorldState;
}

namespace derivean::render::simulation {
class GpuSimulationEngine;
}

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
    const engine::globe::GlobeRaycastHit& orbitalGlobeHit = {}
);

} // namespace derivean::application::frame
