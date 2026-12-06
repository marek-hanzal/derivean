#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "math/type/Vector3Double.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

SimulationWorldState createInitialSimulationWorld(std::uint64_t randomSeed = 42ULL);

void resetSimulationWorld(SimulationWorldState& worldState);

void landAtPlanetDirection(
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& unitDirection
);

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode);

// Advances the player across the spherical planet and queues GPU-side domain shifts when re-anchoring.
void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
);

// Computes the authoritative 1:1 physical simulation step delta for this frame (0.0 when paused).
double consumeFrameSimulationDeltaSeconds(
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) noexcept;

// Applies GPU-readback surface probe height (for Walk mode) and builds the live HUD telemetry report.
FrameDiagnosticReport buildFrameDiagnosticReport(
    SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond
) noexcept;

} // namespace derivean::engine::world
