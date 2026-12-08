#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"

#include "planet/atmosphere/fn/ComputeAtmosphereDynamicsWaveSpeedBound.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kWaveSpeedTelemetryByteCount = 16U;

double decodePeakWaveSpeedBits(std::uint32_t rawBits) noexcept {
    const float decodedSpeed = std::bit_cast<float>(rawBits);
    return (std::isfinite(decodedSpeed) && decodedSpeed > 0.0f) ? static_cast<double>(decodedSpeed) : 0.0;
}

} // namespace

bool initializeAtmosphereWaveSpeedTelemetryBuffers(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationResources& resources
) noexcept {
    constexpr std::array<std::uint32_t, 4> zeroTelemetryWords{0U, 0U, 0U, 0U};
    const SDL_GPUBufferUsageFlags computeStorageUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    resources.planetAtmospherePeakWaveSpeedBuffer = graphicsDevice.createInitializedStorageBuffer(
        computeStorageUsage, zeroTelemetryWords.data(), kWaveSpeedTelemetryByteCount
    );
    const SDL_GPUTransferBufferCreateInfo uploadDescription{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, kWaveSpeedTelemetryByteCount, 0U
    };
    const SDL_GPUTransferBufferCreateInfo downloadDescription{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kWaveSpeedTelemetryByteCount, 0U
    };
    resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer =
        SDL_CreateGPUTransferBuffer(resources.gpuDevice, &uploadDescription);
    resources.planetAtmospherePeakWaveSpeedDownloadBuffer =
        SDL_CreateGPUTransferBuffer(resources.gpuDevice, &downloadDescription);
    if (resources.planetAtmospherePeakWaveSpeedBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedDownloadBuffer == nullptr) {
        return false;
    }
    void* mappedZeroUpload =
        SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer, false);
    if (mappedZeroUpload == nullptr) {
        return false;
    }
    std::memcpy(mappedZeroUpload, zeroTelemetryWords.data(), kWaveSpeedTelemetryByteCount);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer);
    return true;
}

bool clearAtmospherePeakWaveSpeedTelemetryOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources
) noexcept {
    if (commandBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{
        resources.planetAtmospherePeakWaveSpeedZeroUploadBuffer, 0U
    };
    const SDL_GPUBufferRegion destinationRegion{
        resources.planetAtmospherePeakWaveSpeedBuffer, 0U, kWaveSpeedTelemetryByteCount
    };
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

double readDownloadedAtmospherePeakWaveSpeedMetersPerSecond(
    const GpuSimulationResources& resources
) noexcept {
    if (resources.gpuDevice == nullptr || resources.planetAtmospherePeakWaveSpeedDownloadBuffer == nullptr) {
        return 0.0;
    }
    void* mappedPointer =
        SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmospherePeakWaveSpeedDownloadBuffer, false);
    if (mappedPointer == nullptr) {
        return 0.0;
    }
    std::uint32_t peakBits = 0U;
    std::memcpy(&peakBits, mappedPointer, sizeof(peakBits));
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.planetAtmospherePeakWaveSpeedDownloadBuffer);
    return decodePeakWaveSpeedBits(peakBits);
}

double downloadAtmospherePeakWaveSpeedBlocking(
    const GpuSimulationResources& resources
) noexcept {
    if (resources.gpuDevice == nullptr || resources.planetAtmospherePeakWaveSpeedBuffer == nullptr) {
        return 0.0;
    }
    const auto releaseTransferBuffer = [gpuDevice = resources.gpuDevice](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> privateDownloadBuffer{
        nullptr, releaseTransferBuffer
    };
    SDL_GPUTransferBuffer* downloadBuffer = resources.planetAtmospherePeakWaveSpeedDownloadBuffer;
    if (downloadBuffer == nullptr || resources.pendingPlanetReadbackFence != nullptr ||
        resources.recordedPlanetReadback.has_value()) {
        const SDL_GPUTransferBufferCreateInfo description{
            SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kWaveSpeedTelemetryByteCount, 0U
        };
        privateDownloadBuffer.reset(SDL_CreateGPUTransferBuffer(resources.gpuDevice, &description));
        downloadBuffer = privateDownloadBuffer.get();
    }
    if (downloadBuffer == nullptr) {
        return 0.0;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return 0.0;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return 0.0;
    }
    const SDL_GPUBufferRegion sourceRegion{
        resources.planetAtmospherePeakWaveSpeedBuffer, 0U, kWaveSpeedTelemetryByteCount
    };
    const SDL_GPUTransferBufferLocation destinationLocation{downloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return 0.0;
    }
    const bool completed = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    if (!completed) {
        return 0.0;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(resources.gpuDevice, downloadBuffer, false);
    if (mappedPointer == nullptr) {
        return 0.0;
    }
    std::uint32_t peakBits = 0U;
    std::memcpy(&peakBits, mappedPointer, sizeof(peakBits));
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, downloadBuffer);
    return decodePeakWaveSpeedBits(peakBits);
}

void initializeAtmosphereDynamicsSpeedBoundFromInitialState(
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto initialPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );
    resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    resources.planetAtmospherePeakWaveSpeedTelemetryValid = false;
    resources.cachedAtmosphereDynamicsSpeedBound =
        derivean::simulation::planet::computeAtmosphereDynamicsWaveSpeedBound(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.initialPlanetState,
            initialPlanetDiagnostics,
            0.0
        );
}

void refreshAtmosphereDynamicsSpeedBound(
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double observedPeakWaveSpeedMetersPerSecond
) noexcept {
    resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond = observedPeakWaveSpeedMetersPerSecond;
    resources.cachedAtmosphereDynamicsSpeedBound =
        derivean::simulation::planet::computeAtmosphereDynamicsWaveSpeedBound(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            worldState.latestPlanetDiagnostics,
            observedPeakWaveSpeedMetersPerSecond
        );
}

} // namespace derivean::render::simulation
