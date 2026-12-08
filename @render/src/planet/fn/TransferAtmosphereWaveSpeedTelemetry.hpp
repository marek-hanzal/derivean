#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Initializes cached atmosphere dynamics wave-speed bounds strictly from initialPlanetState
// and its freshly derived diagnostics (shared identically by engine init and GPU reset, #384).
void initializeAtmosphereDynamicsSpeedBoundFromInitialState(
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState
) noexcept;

// Refreshes cached host/GPU atmosphere dynamics wave-speed bounds from the synchronized world state (#384).
void refreshAtmosphereDynamicsSpeedBound(
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double observedPeakWaveSpeedMetersPerSecond
) noexcept;

// Allocates the 16-byte GPU peak wave-speed telemetry storage buffer plus immutable zero upload
// and download staging buffers used to measure realized peak (|u| + c_s) across dynamics substeps (#384).
bool initializeAtmosphereWaveSpeedTelemetryBuffers(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationResources& resources
) noexcept;

// Resets the 16-byte GPU peak wave-speed telemetry buffer to zero before a dynamics step.
bool clearAtmospherePeakWaveSpeedTelemetryOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources
) noexcept;

// Reads the peak wave speed [m/s] from the already-downloaded async transfer buffer.
double readDownloadedAtmospherePeakWaveSpeedMetersPerSecond(
    const GpuSimulationResources& resources
) noexcept;

// Downloads the 16-byte GPU peak wave-speed telemetry buffer synchronously.
double downloadAtmospherePeakWaveSpeedBlocking(
    const GpuSimulationResources& resources
) noexcept;

} // namespace derivean::render::simulation
