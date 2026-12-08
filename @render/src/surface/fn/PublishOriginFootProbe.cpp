#include "surface/fn/PublishOriginFootProbe.hpp"
#include "horizon/fn/RecordHorizonSeamPatch.hpp"
#include "surface/fn/DispatchSurfaceProbe.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/DecodeGpuSurfaceProbeReadback.hpp"
#include "player/contact/fn/HasPlayerSupportAtLandingHeight.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "readback/type/SurfaceProbeUniforms.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::render::simulation {

bool publishAuthoritativeGpuOriginFootProbe(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool resetCameraHorizontalAndPitch
) noexcept {
    if (resources.gpuDevice == nullptr ||
        resources.surfaceProbePipeline == nullptr ||
        resources.probeOutputBuffer == nullptr ||
        resources.materialTableBuffer == nullptr ||
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex] == nullptr ||
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex] == nullptr ||
        resources.probeHorizonSeamPatchBuffer == nullptr) {
        return false;
    }

    constexpr auto probeSlotCount = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);
    std::uint32_t probeSlot = probeSlotCount;
    for (std::uint32_t offset = 0U; offset < probeSlotCount; ++offset) {
        const auto candidateSlot = (resources.nextProbeBufferIndex + offset) % probeSlotCount;
        const bool hasRecordedDownload =
            resources.lastDispatchedIncludedProbe && candidateSlot == resources.lastDispatchedProbeSlot;
        if (!hasRecordedDownload && resources.probeFences[candidateSlot] == nullptr &&
            resources.probeDownloadBuffers[candidateSlot] != nullptr) {
            probeSlot = candidateSlot;
            break;
        }
    }
    if (probeSlot == probeSlotCount) {
        // Leave readback retirement to the frame harvest so a failed origin probe cannot discard an unread sample.
        return false;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }

    const glm::vec3 savedCameraPositionMeters = worldState.cameraState.surfacePositionMeters;
    const float probeEastMeters = resetCameraHorizontalAndPitch ? 0.0f : savedCameraPositionMeters.x;
    const float probeNorthMeters = resetCameraHorizontalAndPitch ? 0.0f : -savedCameraPositionMeters.z;
    // The probe dispatch also takes the collision patch center from the camera position.
    worldState.cameraState.surfacePositionMeters.x = probeEastMeters;
    worldState.cameraState.surfacePositionMeters.z = -probeNorthMeters;

    const bool dispatched = dispatchSurfaceRaymarchProbe(
        commandBuffer,
        resources,
        worldState,
        glm::vec3{probeEastMeters, 1000.0f, -probeNorthMeters},
        glm::vec3{0.0f, -1.0f, 0.0f}
    );

    worldState.cameraState.surfacePositionMeters = savedCameraPositionMeters;

    SDL_GPUCopyPass* copyPass = dispatched ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        horizon::resolveHorizonSeamPatchSubmission(resources.probeHorizonSeamPatchCache, commandBuffer, false);
        return false;
    }
    SDL_GPUBufferRegion probeSource{
        resources.probeOutputBuffer,
        0U,
        static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
    };
    SDL_GPUTransferBufferLocation probeDestination{resources.probeDownloadBuffers[probeSlot], 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &probeSource, &probeDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    horizon::resolveHorizonSeamPatchSubmission(resources.probeHorizonSeamPatchCache, commandBuffer, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool probeReady = SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    if (!probeReady) {
        return false;
    }

    void* mappedProbe = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.probeDownloadBuffers[probeSlot], false);
    if (mappedProbe == nullptr) {
        return false;
    }
    engine::gpu::GpuSurfaceProbeResult probeResult{};
    const bool decoded = engine::gpu::decodeGpuSurfaceProbeReadback(mappedProbe, probeResult);
    SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.probeDownloadBuffers[probeSlot]);
    if (!decoded || (resetCameraHorizontalAndPitch &&
        (!(probeResult.patchValidFlag > 0.5f) || !std::isfinite(probeResult.playerFootSurfaceHeightMeters)))) {
        return false;
    }

    // Origin-foot probes trace a vertical nadir ray strictly for foot elevation and 32x32 collision patches;
    // clear crosshair hit fields so neither HUD nor Shift+Click teleport treats the nadir ray as a crosshair sample (#112 P2).
    probeResult.hitFoundFlag = 0.0f;
    probeResult.hitEastMeters = 0.0f;
    probeResult.hitNorthMeters = 0.0f;
    probeResult.hitSurfaceHeightMeters = 0.0f;
    probeResult.fluidDepthMeters = 0.0f;
    probeResult.temperatureKelvin = 0.0f;
    probeResult.velocityEastMetersPerSecond = 0.0f;
    probeResult.velocityNorthMetersPerSecond = 0.0f;
    probeResult.depthRateMetersPerSecond = 0.0f;
    probeResult.temperatureRateKelvinPerSecond = 0.0f;
    probeResult.hitDomainIndex = 0.0f;
    probeResult.bedrockElevationMeters = 0.0f;
    probeResult.gpuMaterialIndex = 0.0f;
    probeResult.solidFraction = 0.0f;
    probeResult.poreMoistureFraction = 0.0f;
    probeResult.hitViscosityPascalSeconds = 0.0f;
    probeResult.hasRayMetadata = false;
    probeResult.hasCrosshairRaySample = false;
    probeResult.probeAnchorGeneration = worldState.surfaceAnchorGeneration;
    probeResult.domain3RemainderEastMeters = static_cast<float>(resources.domainShiftRemainderEastMeters[3U]);
    probeResult.domain3RemainderNorthMeters = static_cast<float>(resources.domainShiftRemainderNorthMeters[3U]);

    resources.latestProbeResult = probeResult;
    resources.publishedProbeSequence = resources.nextProbeSequence++;
    resources.nextProbeBufferIndex = (probeSlot + 1U) % probeSlotCount;
    worldState.latestSurfaceProbeResult = resources.latestProbeResult;

    const float targetEyeY =
        probeResult.playerFootSurfaceHeightMeters + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    if (resetCameraHorizontalAndPitch) {
        worldState.cameraState.surfacePitchRadians = -0.14f;
        worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, targetEyeY, 0.0f};
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = engine::player::hasPlayerSupportAtLandingHeight(probeResult);
        worldState.playerLocomotion.isIntentionallySubmerged = false;
    } else if (worldState.cameraState.isWalkModeEnabled ||
               worldState.cameraState.surfacePositionMeters.y < targetEyeY) {
        worldState.cameraState.surfacePositionMeters.y = targetEyeY;
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
    }
    return true;
}

} // namespace derivean::render::simulation
