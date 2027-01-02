#pragma once

namespace derivean::core {
class WorkQueue;
}

namespace derivean::simulation::scratchMemory {

// Releases all registered thread_local Deep-Time scratch buffers and caches on the calling thread and, when provided,
// across every worker thread in workQueue. Safe to call after Deep-Time generation finishes or when entering Day-Time.
void releaseSimulationScratchMemory(core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::scratchMemory
