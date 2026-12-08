#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include <cstdint>

namespace derivean::render::simulation {

// Atomically maps downloaded planet cell, mantle layer, and atmosphere transfer buffers before copying
// any payload into destination memory so a partial mapping failure leaves all outputs untouched.
bool copyDownloadedPlanetStateMantleAndAtmosphere(
    const GpuSimulationResources& resources,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept;

// Downloads planet cell, mantle layer, and atmosphere buffers from their active slots in one copy pass + one fence.
// Uses private transfer buffers when an asynchronous readback owns the shared staging buffers.
bool downloadPlanetStateMantleAndAtmosphereBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    std::uint32_t atmosphereBufferIndex,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept;

// Downloads only the atmosphere cell state buffer from the specified slot in one copy pass + one fence.
// Uses a private transfer buffer when an asynchronous readback owns the shared staging buffer.
bool downloadPlanetAtmosphereStateBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    void* destinationAtmosphereCellData,
    std::uint32_t atmosphereCellByteCount
) noexcept;

} // namespace derivean::render::simulation
