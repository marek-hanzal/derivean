#pragma once

#include <algorithm>
#include <cstddef>
#include <thread>

namespace derivean::engine::workerPool {

// Bounded interactive main-thread worker pool shared sequentially across surface flow stepping, relief preparation,
// and 3D surface frame meshing without oversubscribing Deep-Time simulation workers.
[[nodiscard]] inline std::size_t computeInteractiveWorkQueueThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 6U);
}

// Bounded shared Performance-core worker pool leased exclusively by latency-critical foreground workers (such as
// off-thread Jolt Surface Nets collision mesh extraction) so active gameplay physics stays on Performance cores.
[[nodiscard]] inline std::size_t computeSharedPerformanceWorkQueueThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 4U);
}

// Bounded shared Utility worker pool leased exclusively by background preparation workers (map build, globe tile
// bake, and asynchronous surface-flow catch-up) so multiple background services never spawn competing thread pools.
[[nodiscard]] inline std::size_t computeSharedUtilityWorkQueueThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 4U, 2U, 4U);
}

// Bounded shared Efficiency-core worker pool leased exclusively by background persistence jobs (Deep-Time checkpoint
// Zstandard compression and delta autosave) so background I/O and compression remain off Performance cores.
[[nodiscard]] inline std::size_t computeSharedEfficiencyWorkQueueThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 4U, 2U, 4U);
}

} // namespace derivean::engine::workerPool
