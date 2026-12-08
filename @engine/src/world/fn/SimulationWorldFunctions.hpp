#pragma once

#include "globe/type/GlobeRaycastHit.hpp"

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

// High-precision split simulation clock helpers keeping elapsedSimulationClock authoritative and
// synchronized with the mirrored elapsedSimulationSeconds scalar (#132).
simulation::time::SimulationClock readWorldSimulationClock(const SimulationWorldState& worldState) noexcept;
simulation::time::SimulationClock resolveWorldSimulationClock(SimulationWorldState& worldState) noexcept;
void setWorldSimulationClock(
    SimulationWorldState& worldState,
    const simulation::time::SimulationClock& simulationClock
) noexcept;
void setWorldSimulationClockSeconds(
    SimulationWorldState& worldState,
    double epochSeconds,
    double localSeconds = 0.0
) noexcept;
simulation::time::SimulationClock advanceWorldSimulationClock(
    SimulationWorldState& worldState,
    double deltaSeconds
) noexcept;

// Computes the authoritative 1:1 physical simulation step delta for this frame (0.0 when paused).
double consumeFrameSimulationDeltaSeconds(
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) noexcept;

// Record elapsed live time independently of frame submission. The submission snapshot protects the debit.
inline constexpr double kCanonicalMicroStepSeconds = 1.0 / 60.0;
void accumulateLiveSimulationTime(SimulationWorldState& worldState, double wallDeltaSeconds) noexcept;
std::uint32_t consumeDeterministicMicroStepCount(
    SimulationWorldState& worldState,
    std::uint32_t maximumStepsPerFrame = 4U
) noexcept;

// Queues visible frame-budgeted orbital evolution (switches to OrbitalGlobe if invoked on the surface).
void queueOrbitalTimeWarpDuration(SimulationWorldState& worldState, double durationSeconds) noexcept;
void setOrbitalWarpRate(SimulationWorldState& worldState, double rateSecondsPerRealSecond) noexcept;
// Finds the next canonical quantum, accounting for continuous work held by Pause.
double computeReadyOrbitalWarpStepSeconds(
    const SimulationWorldState& worldState,
    double pendingWarpSeconds,
    double pendingContinuousWarpSeconds,
    bool isPendingWarpGeological
) noexcept;

// Reports active continuous playback or a queued quantum that can run now.
bool hasActiveOrbitalTimeWarpWork(const SimulationWorldState& worldState) noexcept;

// Authoritative planetary surface elevation envelope [m] relative to reference sphere planetRadiusMeters (datum = 0 m).
// Derived from PlanetConfiguration + PlanetInteriorConfiguration physical bounds and observed latestPlanetDiagnostics (#120).
struct SurfaceReliefEnvelope {
    double minSurfaceElevationMeters = -11256.0;
    double maxSurfaceElevationMeters = 11256.0;
};

// Computes the conservative global surface elevation envelope [m] (relative to planetRadiusMeters) shared by
// the planetary horizon crosshair probe and flight collision clearance checks (#120).
SurfaceReliefEnvelope computePlanetarySurfaceReliefEnvelope(const SimulationWorldState& worldState) noexcept;

// Builds the live HUD telemetry report from the world and the supplied probe.
FrameDiagnosticReport buildFrameDiagnosticReport(
    const SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond,
    double framePreparationAndSubmissionMilliseconds = 0.0,
    const globe::GlobeRaycastHit& orbitalGlobeHit = {}
) noexcept;

} // namespace derivean::engine::world
