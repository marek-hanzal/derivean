#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include <cstdint>

namespace derivean::render::simulation {

// Atomically maps both downloaded planet cell and mantle layer transfer buffers before copying
// either payload into destination memory. If either buffer is missing or fails to map, neither
// destination buffer is modified and any mapped buffer is cleanly unmapped (#142).
bool copyDownloadedPlanetStateAndMantle(
    const GpuSimulationResources& resources,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept;

// Downloads planet and mantle buffers from the same slot in one copy pass + one fence (#111, #142).
// Uses private transfer buffers when an asynchronous publication owns the shared staging.
bool downloadPlanetStateAndMantleBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t planetBufferIndex,
    void* destinationPlanetCellData,
    std::uint32_t planetCellByteCount,
    void* destinationMantleLayerData,
    std::uint32_t mantleLayerByteCount
) noexcept;

} // namespace derivean::render::simulation
