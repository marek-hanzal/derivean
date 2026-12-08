#pragma once

#include "gpu/type/GpuSimulationResources.hpp"

#include <cstdint>

namespace derivean::render::simulation {

// Copies an already-completed asynchronous atmospheric tracer download from the shared staging buffer (#385).
bool copyDownloadedPlanetAtmosphereTracerState(
    const GpuSimulationResources& resources,
    void* destinationTracerCellData,
    std::uint32_t tracerCellByteCount
) noexcept;

// Performs a blocking GPU->CPU download of a resident 2-layer atmospheric tracer state slot without
// disturbing any in-flight asynchronous readback transfer buffer (#385).
bool downloadPlanetAtmosphereTracerStateBlocking(
    const GpuSimulationResources& resources,
    std::uint32_t tracerBufferIndex,
    void* destinationTracerCellData,
    std::uint32_t tracerCellByteCount
) noexcept;

} // namespace derivean::render::simulation
