#pragma once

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

// Moves the player across the continuous spherical planet surface, keeping eye height above
// local terrain in Walk mode and seamlessly advancing SurfaceAnchor around the sphere.
void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
);

void stepSimulationWorld(SimulationWorldState& worldState, double frameDeltaSeconds);

FrameDiagnosticReport inspectSimulationWorld(
    const SimulationWorldState& worldState,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond
) noexcept;

} // namespace derivean::engine::world
