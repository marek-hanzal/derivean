#pragma once

#include "unified-memory/constant/UnifiedMemoryConstants.hpp"
#include "unified-memory/schema/UnifiedMemoryArchitectureKind.hpp"

#include <cstdint>

namespace derivean::render::unifiedMemory {

// Immutable hardware memory capability summary probed once during GraphicsDevice initialization.
// References: Apple Inc. Metal Resource Storage Modes (MTLDevice.hasUnifiedMemory, MTLStorageModeShared),
// Khronos Vulkan (DEVICE_LOCAL | HOST_VISIBLE Resizable BAR), Microsoft Direct3D 12 GPU Upload Heap (docs/credits.md).
struct UnifiedMemoryCapabilities {
    UnifiedMemoryArchitectureKind architectureKind = UnifiedMemoryArchitectureKind::DiscreteStagedOnly;
    bool hardwareSupportsUnifiedMemory = false;
    bool appleSiliconArm64 = false;
    bool metalUnifiedMemoryReported = false;
    bool windowsResizableBarReported = false;
    bool direct3D12GpuUploadHeapReported = false;
    bool vulkanDeviceLocalHostVisibleReported = false;
    bool persistentRingSupported = false;
    std::uint64_t recommendedWorkingSetBytes = 0ULL;
    std::uint64_t hostVisibleDeviceLocalHeapBytes = 0ULL;
    std::uint32_t frameSlotCount = unifiedMemoryFrameSlotCount;
    std::uint32_t bufferAlignmentBytes = unifiedMemoryBufferPlacementAlignmentBytes;
    std::uint32_t textureAlignmentBytes = unifiedMemoryTexturePlacementAlignmentBytes;

    [[nodiscard]] constexpr bool isZeroCopyFastPathCapable() const noexcept {
        return hardwareSupportsUnifiedMemory && persistentRingSupported;
    }
};

} // namespace derivean::render::unifiedMemory
