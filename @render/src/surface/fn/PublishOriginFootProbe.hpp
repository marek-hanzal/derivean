#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Dispatches the authoritative GPU SurfaceProbe.comp shader at the player/origin footprint,
// reads back the exact GPU foot elevation and 32x32 fine/coarse collision patches (without publishing
// the vertical nadir ray as a crosshair hit), and publishes them together with grounded camera elevation (#112).
bool publishAuthoritativeGpuOriginFootProbe(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool resetCameraHorizontalAndPitch
) noexcept;

} // namespace derivean::render::simulation
