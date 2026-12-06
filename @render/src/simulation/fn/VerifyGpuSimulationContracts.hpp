#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Verifies issue #73: race-free two-way GPU AMR coupling produces bit-identical results across
// repeated runs on nonuniform data and samples the committed pre-restriction coarse state.
bool verifyDeterministicSurfaceCouplingOverlap(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& gpuSimulationEngine
);

// Verifies issue #72: same-site re-landing preserves live evolved GPU state bit-identically,
// distant antipode detour + time advance + return matches a no-detour reference world, and
// opening/closing regions preserves global planetary mass and thermal budgets.
bool verifyLandingPersistenceAndWorldAccounting(
    const device::GraphicsDevice& graphicsDevice
);

} // namespace derivean::render::simulation
