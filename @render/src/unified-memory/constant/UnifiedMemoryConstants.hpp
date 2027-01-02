#pragma once

#include <cstdint>

namespace derivean::render::unifiedMemory {

// Triple-buffered frames-in-flight ring depth matching SDL3's maximum allowed frames in flight (3).
inline constexpr std::uint32_t unifiedMemoryFrameSlotCount = 3U;

// Initial persistent upload ring capacity per frame-in-flight slot (8 MiB x 3 = 24 MiB total shared ring).
// Accommodates up to two coalesced 2.75 MiB clipmap rings plus frame uniforms with zero steady-state ring growth;
// grows geometrically on demand only when a single frame bursts beyond capacity.
inline constexpr std::uint32_t unifiedMemoryInitialSlotCapacityBytes = 8U * 1024U * 1024U;

// Upper safety cap per frame-in-flight upload ring slot (64 MiB).
inline constexpr std::uint32_t unifiedMemoryMaximumSlotCapacityBytes = 64U * 1024U * 1024U;

// Buffer sub-allocation alignment satisfying Metal (256 B), Vulkan uniform/storage alignment, and Direct3D 12 constant
// buffer placement alignment (256 B).
inline constexpr std::uint32_t unifiedMemoryBufferPlacementAlignmentBytes = 256U;

// Texture sub-allocation alignment satisfying Direct3D 12 texture placement alignment (512 B) so SDL3 avoids temporary
// alignment staging copies on Direct3D 12 (SDL_gpu.h SDL_GPUTextureTransferInfo contract).
inline constexpr std::uint32_t unifiedMemoryTexturePlacementAlignmentBytes = 512U;

// Minimum DEVICE_LOCAL | HOST_VISIBLE heap size (256 MiB exclusive) distinguishing Resizable BAR / Smart Access Memory
// or integrated unified memory from legacy discrete 256 MiB PCIe BAR apertures.
inline constexpr std::uint64_t unifiedMemoryResizableBarMinimumHeapBytes = 256ULL * 1024ULL * 1024ULL;

// Pre-reserved queued copy-command capacities inside each frame upload batch to guarantee zero steady-state heap
// mallocs.
inline constexpr std::uint32_t unifiedMemoryInitialBatchBufferCommandCapacity = 64U;
inline constexpr std::uint32_t unifiedMemoryInitialBatchTextureCommandCapacity = 32U;

} // namespace derivean::render::unifiedMemory
