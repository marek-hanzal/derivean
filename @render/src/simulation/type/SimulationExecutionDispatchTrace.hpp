#pragma once

#include <cstdint>

namespace derivean::render::simulation {

// Lightweight zero-allocation bitmask trace of typed SimulationPassIdentifier passes executed by GPU dispatch.
struct SimulationExecutionDispatchTrace {
    std::uint64_t lastPlanetStepPassMask = 0ULL;
    std::uint64_t lastPlanetRadiativeJumpPassMask = 0ULL;
    std::uint64_t lastSurfaceStepPassMask = 0ULL;
    std::uint64_t lastSurfaceRadiativeJumpPassMask = 0ULL;
};

} // namespace derivean::render::simulation
