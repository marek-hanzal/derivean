#pragma once

#include <cstdint>

namespace derivean::render::unifiedMemory {

// Physical host-to-GPU memory topology discovered via public platform APIs (Metal, Direct3D 12, Vulkan).
enum class UnifiedMemoryArchitectureKind : std::uint8_t {
    DiscreteStagedOnly = 0U,
    AppleSiliconUnifiedMemory = 1U,
    WindowsResizableBarDeviceLocalHostVisible = 2U,
    WindowsDirect3D12UnifiedMemory = 3U,
};

// Runtime execution path override enabling deterministic A/B parity and performance verification on unified-memory
// hosts.
enum class UnifiedMemoryPathOverride : std::uint8_t {
    Automatic = 0U,
    ForceStagedFallback = 1U,
};

} // namespace derivean::render::unifiedMemory
