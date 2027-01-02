#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"

#include <cstddef>

namespace derivean::engine::frameArena {

// Align arena instances and backing slabs to 128 bytes to match Apple Silicon L2 coherence granules (Apple Inc. 2022,
// Apple Silicon CPU Optimization Guide) and eliminate cross-thread false sharing on arm64 (128 B) and x86-64 (64 B).
inline constexpr std::size_t frameArenaCacheLineAlignmentBytes = concurrency::cacheLineAlignmentBytes;

// Default per-thread contiguous backing slab capacities (allocated once per thread, reset in O(1) per frame/scope).
inline constexpr std::size_t defaultMainThreadFrameArenaCapacityBytes = 4U * 1024U * 1024U;
inline constexpr std::size_t defaultWorkerThreadScratchArenaCapacityBytes = 1U * 1024U * 1024U;

inline constexpr std::size_t maximumSupportedFrameArenaAlignmentBytes = 4096U;
inline constexpr std::size_t defaultFrameArenaAllocationAlignmentBytes = alignof(std::max_align_t);

} // namespace derivean::engine::frameArena
