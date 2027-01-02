#pragma once

#include "performance-benchmark/schema/FrameAllocationSnapshot.hpp"

namespace derivean::application::benchmark {

// Registers SDL_SetMemoryFunctions hooks (must be called before SDL_Init) so per-frame SDL heap allocations
// are captured alongside global C++ operator new allocations inside the standalone benchmark binary.
[[nodiscard]] bool installSdlAllocationTracking() noexcept;

// Resets and activates lock-free per-frame heap allocation counting.
void beginFrameAllocationMeasurement() noexcept;

// Deactivates per-frame heap allocation counting and returns the exact counts recorded during the frame.
[[nodiscard]] FrameAllocationSnapshot finishFrameAllocationMeasurement() noexcept;

} // namespace derivean::application::benchmark
