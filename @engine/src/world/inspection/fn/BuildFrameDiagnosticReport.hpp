#pragma once

#include "globe/type/GlobeRaycastHit.hpp"
#include "world/type/FrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

// Builds the live HUD telemetry report from the world and the displayed globe hit.
FrameDiagnosticReport buildFrameDiagnosticReport(
    const SimulationWorldState& worldState,
    float viewportAspectRatio,
    float pointerNormalizedX,
    float pointerNormalizedY,
    double frameRateFramesPerSecond,
    double framePreparationAndSubmissionMilliseconds = 0.0,
    const globe::GlobeRaycastHit& orbitalGlobeHit = {}
) noexcept;

} // namespace derivean::engine::world
