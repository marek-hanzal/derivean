#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

namespace derivean::application::test {

// Verifies issue #73: race-free two-way GPU AMR coupling produces bit-identical results across
// repeated runs on nonuniform data and samples the committed pre-restriction coarse state.
bool verifyDeterministicSurfaceCouplingOverlap(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
);

// Verifies issue #72: same-site re-landing preserves live evolved GPU state bit-identically,
// distant antipode detour + time advance + return matches a no-detour reference world, and
// opening/closing regions preserves global planetary mass and thermal budgets.
bool verifyLandingPersistenceAndWorldAccounting(
    const render::device::GraphicsDevice& graphicsDevice
);

// Verifies Slice 1: live GPU Stefan-Boltzmann radiative cooling and multi-month/multi-year deep-time
// jumps conserve E_thermal + E_radiated == E_0 across the global SCVT planet and all 4 surface domains,
// cool planet and surface coherently, and preserve bit-identical detour replay across deep-time jumps.
bool verifyRadiativeCoolingAndDeepTimeJump(
    const render::device::GraphicsDevice& graphicsDevice
);

} // namespace derivean::application::test
