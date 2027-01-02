#pragma once

#include <cstdint>
#include <limits>

namespace derivean::render::renderGraph {

// Sentinel values for unassigned render-graph resource identifiers, physical slots, and pass indices.
inline constexpr std::uint32_t invalidTransientResourceIdentifier = std::numeric_limits<std::uint32_t>::max();
inline constexpr std::uint32_t invalidPhysicalSlotIndex = std::numeric_limits<std::uint32_t>::max();
inline constexpr std::uint32_t invalidRenderGraphPassIndex = std::numeric_limits<std::uint32_t>::max();

// Portable 256-byte buffer size alignment satisfying Metal, Direct3D 12, and Vulkan storage buffer requirements.
inline constexpr std::uint32_t minimumTransientBufferAlignmentBytes = 256U;

} // namespace derivean::render::renderGraph
