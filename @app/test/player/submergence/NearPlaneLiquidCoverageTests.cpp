// One offscreen render fixture measures coverage while varying underwater camera depth, medium, and angle (788 lines).
#include "player/fixture/PlayerWaveScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "camera/type/CameraRay.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::submergence {

// 3g. #127 P2 Finding 2 regression: shallow submergence INSIDE the 8 cm camera near plane
//     (2 cm, 5 cm, 15 cm, 1.50 m below flat surface) looking steeply upward (pitch = 1.45 rad)
//     must render ZERO dark/starfield void pixels across the entire transition in both magma & water.
bool verifyNearPlaneLiquidCoverage(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& graphicsDevice = fixture.graphicsDevice;
    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;
    const float waterMaterialSlot = fixture.waterMaterialSlot;

    render::world::WorldRenderer transitionRenderer;
    if (!transitionRenderer.initialize(graphicsDevice)) {
        waveEngine.shutdown();
        return false;
    }
    constexpr std::uint32_t kTransitionWidthPixels = 128U;
    constexpr std::uint32_t kTransitionHeightPixels = 72U;
    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    const bool isBlueGreenRedAlpha =
        (colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
         colorFormat == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);

    SDL_GPUTextureCreateInfo colorInfo{};
    colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorInfo.format = colorFormat;
    colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    colorInfo.width = kTransitionWidthPixels;
    colorInfo.height = kTransitionHeightPixels;
    colorInfo.layer_count_or_depth = 1U;
    colorInfo.num_levels = 1U;
    colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTextureCreateInfo depthInfo = colorInfo;
    depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

    SDL_GPUTexture* colorTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
    SDL_GPUTexture* depthTexture = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
    SDL_GPUTransferBufferCreateInfo downloadInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        kTransitionWidthPixels * kTransitionHeightPixels * 4U,
        0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer =
        SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &downloadInfo);

    bool transitionOk = (colorTexture != nullptr && depthTexture != nullptr && downloadBuffer != nullptr);
    auto verifySubmergenceDepthSweep = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                           double atmosphericPressurePascals, const char* fluidLabel) -> bool {
        std::vector<gpu::GpuSurfaceCellState> flatFluidStates;
        if (!waveEngine.downloadActiveSurfaceStates(flatFluidStates)) {
            return false;
        }
        for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
            const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
            for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                auto& cell = flatFluidStates[domainBase + cellIndex];
                cell.fluidDepthMeters = referenceDepthMeters;
                cell.bedrockElevationMeters = 0.0f;
                cell.temperatureKelvin = temperatureKelvin;
                cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                cell.depthTemperatureProductLow = 0.0f;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = materialSlot;
                cell.thermodynamicMaterialIndex = materialSlot;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            }
        }
        if (!waveEngine.uploadSurfaceStatesBlocking(flatFluidStates)) {
            return false;
        }
        waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
        waveWorld.cameraState.isWalkModeEnabled = true;
        waveWorld.cameraState.surfaceYawRadians = 0.0f;
        waveWorld.cameraState.surfacePitchRadians = 1.45f; // Nearly straight up at clipped near-plane ceiling!
        waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.0f, 0.0f};
        dispatchBlockingWaveProbe(fixture, 0.0);
        const float surfaceMeters = waveWorld.latestSurfaceProbeResult.footCenterSurfaceHeightMeters;

        for (const float depthBelowSurfaceMeters : {0.02f, 0.05f, 0.15f, 1.50f}) {
            waveWorld.cameraState.surfacePositionMeters =
                glm::vec3{0.0f, surfaceMeters - depthBelowSurfaceMeters, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
                waveWorld.cameraState.verticalFieldOfViewRadians,
                static_cast<float>(kTransitionWidthPixels) / static_cast<float>(kTransitionHeightPixels),
                0.08f, // Exact shipping near plane
                5000000.0f
            );
            const glm::mat4 viewMatrix =
                camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
            const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;

            SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            transitionRenderer.drawWorld(
                renderCommandBuffer,
                colorTexture,
                depthTexture,
                {kTransitionWidthPixels, kTransitionHeightPixels},
                waveEngine,
                waveWorld,
                viewProjectionMatrix,
                waveWorld.cameraState.surfacePositionMeters,
                glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
            );
            SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
            SDL_GPUTextureRegion sourceRegion{
                colorTexture, 0U, 0U, 0U, 0U, 0U, kTransitionWidthPixels, kTransitionHeightPixels, 1U
            };
            SDL_GPUTextureTransferInfo destinationInfo{
                downloadBuffer, 0U, kTransitionWidthPixels, kTransitionHeightPixels
            };
            SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
            SDL_EndGPUCopyPass(copyPass);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
            transitionRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

            const auto* mappedPixels = static_cast<const std::uint8_t*>(
                SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false)
            );
            if (mappedPixels == nullptr) {
                return false;
            }
            std::uint32_t darkVoidPixels = 0U;
            constexpr std::uint32_t kPixelCount = kTransitionWidthPixels * kTransitionHeightPixels;
            for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
                const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
                const double red = static_cast<double>(
                    isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]
                );
                const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
                const double blue = static_cast<double>(
                    isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]
                );
                const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                if (luminance < 4.0) {
                    ++darkVoidPixels;
                }
            }
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
            if (darkVoidPixels > 0U) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 Finding 2 %s @ %.2fm pitch=1.45): darkVoidPixels=%u/%u\n",
                    fluidLabel, depthBelowSurfaceMeters, darkVoidPixels, kPixelCount
                );
                return false;
            }
        }
        return true;
    };

    if (transitionOk) {
        transitionOk =
            verifySubmergenceDepthSweep(
                magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0, "magma"
            ) &&
            verifySubmergenceDepthSweep(
                waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0, "water"
            );
    }
    if (transitionOk) {
        // #127 review P2 regression: moving between a +2.0 m ridge (E=1.25 m) and 0.0 m trough
        // (E=0.00 m) with a single delayed probe readback must derive submergence from the
        // camera's own patch column — never painting the sky with magma when 50 cm above local
        // surface, while still covering shallow 2 cm submergence when entering the ridge.
        auto renderAndMeasureSkyLuminance = [&](double& meanLuminanceOut, std::uint32_t& darkPixelCountOut) -> bool {
            const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
                waveWorld.cameraState.verticalFieldOfViewRadians,
                static_cast<float>(kTransitionWidthPixels) / static_cast<float>(kTransitionHeightPixels),
                0.08f,
                5000000.0f
            );
            const glm::mat4 viewMatrix =
                camera::computeCameraViewMatrix(waveWorld.cameraState, camera::ViewMode::SurfaceVoxels);
            const glm::mat4 viewProjectionMatrix = projectionMatrix * viewMatrix;

            SDL_GPUCommandBuffer* renderCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            transitionRenderer.drawWorld(
                renderCommandBuffer,
                colorTexture,
                depthTexture,
                {kTransitionWidthPixels, kTransitionHeightPixels},
                waveEngine,
                waveWorld,
                viewProjectionMatrix,
                waveWorld.cameraState.surfacePositionMeters,
                glm::normalize(glm::vec3{0.25f, 0.90f, 0.35f})
            );
            SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(renderCommandBuffer);
            SDL_GPUTextureRegion sourceRegion{
                colorTexture, 0U, 0U, 0U, 0U, 0U, kTransitionWidthPixels, kTransitionHeightPixels, 1U
            };
            SDL_GPUTextureTransferInfo destinationInfo{
                downloadBuffer, 0U, kTransitionWidthPixels, kTransitionHeightPixels
            };
            SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
            SDL_EndGPUCopyPass(copyPass);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(renderCommandBuffer);
            transitionRenderer.resolveHorizonSubmission(renderCommandBuffer, fence != nullptr);
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

            const auto* mappedPixels = static_cast<const std::uint8_t*>(
                SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false)
            );
            if (mappedPixels == nullptr) {
                return false;
            }
            double luminanceSum = 0.0;
            std::uint32_t darkPixels = 0U;
            constexpr std::uint32_t kPixelCount = kTransitionWidthPixels * kTransitionHeightPixels;
            for (std::uint32_t pixelIndex = 0U; pixelIndex < kPixelCount; ++pixelIndex) {
                const std::size_t byteOffset = static_cast<std::size_t>(pixelIndex) * 4U;
                const double red = static_cast<double>(
                    isBlueGreenRedAlpha ? mappedPixels[byteOffset + 2U] : mappedPixels[byteOffset + 0U]
                );
                const double green = static_cast<double>(mappedPixels[byteOffset + 1U]);
                const double blue = static_cast<double>(
                    isBlueGreenRedAlpha ? mappedPixels[byteOffset + 0U] : mappedPixels[byteOffset + 2U]
                );
                const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
                luminanceSum += luminance;
                if (luminance < 4.0) {
                    ++darkPixels;
                }
            }
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
            meanLuminanceOut = luminanceSum / static_cast<double>(kPixelCount);
            darkPixelCountOut = darkPixels;
            return true;
        };

        auto verifyDelayedRidgeAndTroughTransition = [&](float materialSlot,
                                                         float temperatureKelvin,
                                                         float enthalpyKelvin,
                                                         double atmosphericPressurePascals,
                                                         const char* fluidLabel) -> bool {
            std::vector<engine::gpu::GpuSurfaceCellState> ridgeFluidStates(
                engine::gpu::gpuSurfaceDomainCount * 512U * 512U
            );
            const float planetReferenceDepthMeters =
                static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float referenceDepthMeters =
                    static_cast<float>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
                const float spacingMeters =
                    static_cast<float>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
                const float halfSpanMeters = 256.0f * spacingMeters;
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                    for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                        const float eastMeters =
                            (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                        const float waveHeightOffsetMeters =
                            (domainIndex == 0U && eastMeters >= 0.75f && eastMeters <= 3.25f) ? 2.0f : 0.0f;
                        const float cellDepthMeters = referenceDepthMeters + waveHeightOffsetMeters;
                        auto& cell = ridgeFluidStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                        cell.fluidDepthMeters = cellDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = temperatureKelvin;
                        cell.depthTemperatureProduct = cellDepthMeters * enthalpyKelvin;
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = materialSlot;
                        cell.thermodynamicMaterialIndex = materialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    }
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(ridgeFluidStates)) {
                return false;
            }
            waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = atmosphericPressurePascals;
            waveWorld.cameraState.isWalkModeEnabled = true;
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = 1.45f;

            // 1. Fresh baseline probe at trough (E=0.00 m, Y=0.50 m above 0 m trough).
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            double freshAboveTroughLuminance = 0.0;
            std::uint32_t freshAboveTroughDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(freshAboveTroughLuminance, freshAboveTroughDarkPixels)) {
                return false;
            }

            // 2. Delayed probe captured on +2.0 m ridge (E=1.25 m), then camera moved to E=0.00 m, Y=0.50 m.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, 2.50f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            const float ridgeCenterHeightMeters = waveWorld.latestSurfaceProbeResult.footCenterSurfaceHeightMeters;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
            double delayedAboveTroughLuminance = 0.0;
            std::uint32_t delayedAboveTroughDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(delayedAboveTroughLuminance, delayedAboveTroughDarkPixels)) {
                return false;
            }

            // 3. Delayed probe captured in 0.0 m trough (E=0.00 m), then camera moved 2 cm below +2.0 m ridge.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.50f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, ridgeCenterHeightMeters - 0.02f, 0.0f};
            double delayedShallowSubmergedLuminance = 0.0;
            std::uint32_t delayedShallowSubmergedDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(delayedShallowSubmergedLuminance, delayedShallowSubmergedDarkPixels)) {
                return false;
            }

            // 4. Outside fine (+/-2 m) patch: real GPU Shift+Click teleport 3.15 m from E=2.75 m (+2 m ridge)
            //    onto E=-0.40 m, Y=1.77 m (0 m lowland), rendered BEFORE any fresh probe readback.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{-0.40f, 1.77f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = 1.45f;
            dispatchBlockingWaveProbe(fixture, 0.0);
            double freshTeleportDestLuminance = 0.0;
            std::uint32_t freshTeleportDestDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(freshTeleportDestLuminance, freshTeleportDestDarkPixels)) {
                return false;
            }

            waveWorld.cameraState.surfacePositionMeters = glm::vec3{2.75f, 3.77f, 0.0f};
            const glm::vec3 aimVectorToLowland =
                glm::normalize(glm::vec3{-0.40f, 0.0f, 0.0f} - waveWorld.cameraState.surfacePositionMeters);
            waveWorld.cameraState.surfaceYawRadians =
                std::atan2(aimVectorToLowland.x, -aimVectorToLowland.z);
            waveWorld.cameraState.surfacePitchRadians = std::asin(std::clamp(aimVectorToLowland.y, -1.0f, 1.0f));
            {
                const camera::CameraRay teleportRay = camera::computeCameraRayFromNormalizedScreen(
                    waveWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
                );
                SDL_GPUCommandBuffer* probeCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                waveEngine.dispatchFrameSimulation(
                    probeCommandBuffer, waveWorld, 0.0, teleportRay.origin, teleportRay.directionUnit, false
                );
                SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
                waveEngine.trackSubmittedFence(probeFence, false);
                waveEngine.pollCompletedReadbacks(waveWorld, true);
            }
            const bool teleportedToLowland = player::teleportPlayerToCrosshairTarget(waveWorld);
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = 1.45f;
            double delayedTeleportDestLuminance = 0.0;
            std::uint32_t delayedTeleportDestDarkPixels = 0U;
            if (!teleportedToLowland ||
                !renderAndMeasureSkyLuminance(delayedTeleportDestLuminance, delayedTeleportDestDarkPixels)) {
                return false;
            }

            // 5. Opposite jump outside fine (+/-2 m) patch: fresh probe at E=-0.40 m (0 m lowland),
            //    then move 3.15 m East to E=2.75 m, Y=ridgeH-0.02 m (2 cm below +2 m ridge) BEFORE fresh probe.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{-0.40f, 1.77f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            waveWorld.cameraState.surfacePositionMeters =
                glm::vec3{2.75f, ridgeCenterHeightMeters - 0.02f, 0.0f};
            double delayedOutsideIntoRidgeLuminance = 0.0;
            std::uint32_t delayedOutsideIntoRidgeDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(
                    delayedOutsideIntoRidgeLuminance, delayedOutsideIntoRidgeDarkPixels
                )) {
                return false;
            }

            // 6. Real anchor reanchor (+4.0 m East, generation N -> N+1):
            //    dispatchFrameSimulation shifts GPU surface VRAM on the command buffer WITHOUT polling
            //    the new probe readback back to CPU, so latestSurfaceProbeResult remains stale from the
            //    previous anchor while WorldRenderer::drawWorld renders the shifted world.
            //    (a) ridge (E=1.25 m) -> +4.0 m East onto 0 m plain (Y=0.50 m): must match fresh sky;
            //    (b) plain (E=-1.25 m) -> +4.0 m East into +2 m ridge (Y=ridgeH-0.02 m): must cover with void=0.
            auto restoreRidgeWorldForReanchor = [&]() -> bool {
                waveWorld.pendingGpuShiftEastMeters = 0.0;
                waveWorld.pendingGpuShiftNorthMeters = 0.0;
                return waveEngine.uploadSurfaceStatesBlocking(ridgeFluidStates);
            };

            // 6a: ridge -> +4 m East onto plain (stale ridge probe retained on CPU).
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{1.25f, 2.50f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            const auto staleRidgeProbe = waveWorld.latestSurfaceProbeResult;
            world::moveSurfaceCameraAndReanchor(waveWorld, 4.0f, 0.0f, 0.0f);
            waveWorld.cameraState.surfacePositionMeters.y = 0.50f;
            {
                SDL_GPUCommandBuffer* shiftCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                waveEngine.dispatchFrameSimulation(
                    shiftCommandBuffer,
                    waveWorld,
                    0.0,
                    waveWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
                waveEngine.trackSubmittedFence(shiftFence, false);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            // Explicitly keep the stale pre-reanchor CPU probe (do not poll new probe readback yet).
            waveWorld.latestSurfaceProbeResult = staleRidgeProbe;
            double reanchorAbovePlainLuminance = 0.0;
            std::uint32_t reanchorAbovePlainDarkPixels = 0U;
            const bool reanchorAboveOk =
                renderAndMeasureSkyLuminance(reanchorAbovePlainLuminance, reanchorAbovePlainDarkPixels);
            waveEngine.pollCompletedReadbacks(waveWorld, true);

            // 6b: plain -> +4 m East into +2 m ridge (-2 cm submerged, stale plain probe retained on CPU).
            if (!restoreRidgeWorldForReanchor()) {
                return false;
            }
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{-1.25f, 0.50f, 0.0f};
            dispatchBlockingWaveProbe(fixture, 0.0);
            const auto stalePlainProbe = waveWorld.latestSurfaceProbeResult;
            world::moveSurfaceCameraAndReanchor(waveWorld, 4.0f, 0.0f, 0.0f);
            waveWorld.cameraState.surfacePositionMeters.y = ridgeCenterHeightMeters - 0.02f;
            {
                SDL_GPUCommandBuffer* shiftCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                waveEngine.dispatchFrameSimulation(
                    shiftCommandBuffer,
                    waveWorld,
                    0.0,
                    waveWorld.cameraState.surfacePositionMeters,
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
                waveEngine.trackSubmittedFence(shiftFence, false);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            waveWorld.latestSurfaceProbeResult = stalePlainProbe;
            double reanchorIntoRidgeLuminance = 0.0;
            std::uint32_t reanchorIntoRidgeDarkPixels = 0U;
            const bool reanchorIntoOk =
                renderAndMeasureSkyLuminance(reanchorIntoRidgeLuminance, reanchorIntoRidgeDarkPixels);
            waveEngine.pollCompletedReadbacks(waveWorld, true);
            if (!reanchorAboveOk || !reanchorIntoOk) {
                return false;
            }

            std::printf(
                "[test-gpu] #127 review P2 delayed-probe & teleport/reanchor (%s): "
                "ridgeH=%.2fm | inPatch fresh(%.3f/%u) vs delayed(%.3f/%u) intoRidge(-2cm)=%.3f/%u | "
                "teleport3.15m fresh(%.3f/%u) vs preProbe(%.3f/%u) | outPatchIntoRidge(-2cm)=%.3f/%u | "
                "reanchor4m plain=%.3f/%u intoRidge(-2cm)=%.3f/%u\n",
                fluidLabel,
                ridgeCenterHeightMeters,
                freshAboveTroughLuminance,
                freshAboveTroughDarkPixels,
                delayedAboveTroughLuminance,
                delayedAboveTroughDarkPixels,
                delayedShallowSubmergedLuminance,
                delayedShallowSubmergedDarkPixels,
                freshTeleportDestLuminance,
                freshTeleportDestDarkPixels,
                delayedTeleportDestLuminance,
                delayedTeleportDestDarkPixels,
                delayedOutsideIntoRidgeLuminance,
                delayedOutsideIntoRidgeDarkPixels,
                reanchorAbovePlainLuminance,
                reanchorAbovePlainDarkPixels,
                reanchorIntoRidgeLuminance,
                reanchorIntoRidgeDarkPixels
            );
            if (ridgeCenterHeightMeters < 1.85f ||
                std::abs(delayedAboveTroughLuminance - freshAboveTroughLuminance) > 0.5 ||
                delayedAboveTroughDarkPixels != freshAboveTroughDarkPixels ||
                delayedShallowSubmergedDarkPixels > 0U ||
                std::abs(delayedTeleportDestLuminance - freshTeleportDestLuminance) > 0.5 ||
                delayedTeleportDestDarkPixels != freshTeleportDestDarkPixels ||
                delayedOutsideIntoRidgeDarkPixels > 0U ||
                std::abs(reanchorAbovePlainLuminance - freshTeleportDestLuminance) > 1.0 ||
                reanchorAbovePlainDarkPixels != freshTeleportDestDarkPixels ||
                reanchorIntoRidgeDarkPixels > 0U) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 review P2 delayed-probe/teleport/reanchor %s sky/submergence mismatch)\n",
                    fluidLabel
                );
                return false;
            }
            return true;
        };

        transitionOk =
            verifyDelayedRidgeAndTroughTransition(
                magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, 0.0, "magma"
            ) &&
            verifyDelayedRidgeAndTroughTransition(
                waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, 101325.0, "water"
            );
        if (transitionOk) {
            // #127 P2 review fix regression: on a deferred surface-shift frame (pendingGpuShiftEastMeters
        // or pendingGpuShiftNorthMeters != 0 before GPU VRAM shift commits), rendered terrain geometry,
        // frustum culling, CSM shadows, grain origin, and camera submergence optics must all share one
        // unified resident-buffer coordinate frame and match the post-commit render at zero sim step.
        const auto savedSurfaceAnchor = waveWorld.surfaceAnchor;
        const std::uint64_t savedAnchorGeneration = waveWorld.surfaceAnchorGeneration;
        const double savedAtmosphericPressurePascals =
            waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals;
        std::vector<engine::gpu::GpuSurfaceCellState> savedSurfaceStatesForIsolation;
        transitionOk = waveEngine.downloadActiveSurfaceStates(savedSurfaceStatesForIsolation);

        auto verifyDeferredPendingShiftRenderConsistency = [&](bool testNorthAxis,
                                                               bool testTranslucentWaterBasin,
                                                               const char* caseLabel) -> bool {
            waveWorld.pendingGpuShiftEastMeters = 0.0;
            waveWorld.pendingGpuShiftNorthMeters = 0.0;
            std::vector<engine::gpu::GpuSurfaceCellState> plateauStates(
                engine::gpu::gpuSurfaceDomainCount * 512U * 512U
            );
            const float planetReferenceDepthMeters =
                static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
            const float coldTemperatureKelvin = 293.15f;
            const float coldEnthalpyKelvin = coldTemperatureKelvin + 333500.0f / 4182.0f;
            const float hotTemperatureKelvin = 2250.0f;
            const float hotEnthalpyKelvin = hotTemperatureKelvin + 400000.0f / 1200.0f;
            const float plateauTemperatureKelvin =
                testTranslucentWaterBasin ? coldTemperatureKelvin : hotTemperatureKelvin;
            const float plateauEnthalpyKelvin =
                testTranslucentWaterBasin ? coldEnthalpyKelvin : hotEnthalpyKelvin;
            const float plateauMaterialSlot =
                testTranslucentWaterBasin ? waterMaterialSlot : magmaMaterialSlot;
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float referenceDepthMeters =
                    static_cast<float>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
                const float spacingMeters =
                    static_cast<float>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
                const float halfSpanMeters = 256.0f * spacingMeters;
                const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
                for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
                    const float northMeters =
                        (static_cast<float>(northCell) + 0.5f) * spacingMeters - halfSpanMeters;
                    for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                        const float eastMeters =
                            (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                        const float axisCoordinateMeters = testNorthAxis ? northMeters : eastMeters;
                        const bool isElevatedPlateau = (domainIndex == 0U && axisCoordinateMeters >= 2.0f);
                        const float cellDepthMeters = referenceDepthMeters + (isElevatedPlateau ? 8.0f : 0.0f);
                        const float cellTemperatureKelvin =
                            isElevatedPlateau ? plateauTemperatureKelvin : coldTemperatureKelvin;
                        const float cellEnthalpyKelvin =
                            isElevatedPlateau ? plateauEnthalpyKelvin : coldEnthalpyKelvin;
                        const float cellMaterialSlot =
                            isElevatedPlateau ? plateauMaterialSlot : waterMaterialSlot;
                        auto& cell = plateauStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                        cell.fluidDepthMeters = cellDepthMeters;
                        cell.bedrockElevationMeters = 0.0f;
                        cell.temperatureKelvin = cellTemperatureKelvin;
                        cell.depthTemperatureProduct = cellDepthMeters * cellEnthalpyKelvin;
                        cell.depthTemperatureProductLow = 0.0f;
                        cell.solidFraction = 0.0f;
                        cell.gpuMaterialIndex = cellMaterialSlot;
                        cell.thermodynamicMaterialIndex = cellMaterialSlot;
                        cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                    }
                }
            }
            if (!waveEngine.uploadSurfaceStatesBlocking(plateauStates)) {
                return false;
            }

            waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals =
                testTranslucentWaterBasin ? 101325.0 : 0.0;
            waveWorld.cameraState.isWalkModeEnabled = true;
            waveWorld.cameraState.surfaceYawRadians = 0.0f;
            waveWorld.cameraState.surfacePitchRadians = -1.45f;
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};

            // Capture cold plain baseline at origin before the +4 m move so we verify the hot plateau
            // really differs from the cold plain and cannot pass trivially.
            double coldPlainBaselineLuminance = 0.0;
            std::uint32_t coldPlainBaselineDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(coldPlainBaselineLuminance, coldPlainBaselineDarkPixels)) {
                return false;
            }

            // Normal +4 m move along East (or North) triggers anchor reanchor and queues pendingGpuShift = +4 m,
            // wrapping camera back to (0, 10, 0) BEFORE any GPU shift dispatch commits.
            world::moveSurfaceCameraAndReanchor(
                waveWorld, testNorthAxis ? 0.0f : 4.0f, testNorthAxis ? 4.0f : 0.0f, 0.0f
            );
            const double expectedPendingShift = testNorthAxis
                ? waveWorld.pendingGpuShiftNorthMeters
                : waveWorld.pendingGpuShiftEastMeters;
            if (std::abs(expectedPendingShift - 4.0) > 1.0e-6 ||
                std::abs(waveWorld.cameraState.surfacePositionMeters.x) > 1.0e-5f ||
                std::abs(waveWorld.cameraState.surfacePositionMeters.z) > 1.0e-5f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 deferred shift %s setup): pending=%.3f cam=(%.3f,%.3f,%.3f)\n",
                    caseLabel,
                    expectedPendingShift,
                    waveWorld.cameraState.surfacePositionMeters.x,
                    waveWorld.cameraState.surfacePositionMeters.y,
                    waveWorld.cameraState.surfacePositionMeters.z
                );
                return false;
            }

            // 1. Render BEFORE GPU shift commits: above plateau looking straight down (pitch = -1.45 rad).
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = -1.45f;
            double pendingAboveLuminance = 0.0;
            std::uint32_t pendingAboveDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(pendingAboveLuminance, pendingAboveDarkPixels)) {
                return false;
            }

            // 2. Render BEFORE GPU shift commits: submerged 5 cm below +8 m plateau looking up (pitch = +1.45 rad).
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.95f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = 1.45f;
            double pendingSubmergedUpLuminance = 0.0;
            std::uint32_t pendingSubmergedUpDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(pendingSubmergedUpLuminance, pendingSubmergedUpDarkPixels)) {
                return false;
            }

            // 3. Render BEFORE GPU shift commits: submerged 50 cm below +8 m plateau looking across terrain.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.50f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = -0.35f;
            double pendingSubmergedHorizontalLuminance = 0.0;
            std::uint32_t pendingSubmergedHorizontalDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(
                    pendingSubmergedHorizontalLuminance, pendingSubmergedHorizontalDarkPixels
                )) {
                return false;
            }

            // Commit the exact pending GPU shift with zero simulation step.
            {
                SDL_GPUCommandBuffer* commitCommandBuffer =
                    SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                waveEngine.dispatchFrameSimulation(
                    commitCommandBuffer,
                    waveWorld,
                    0.0,
                    glm::vec3{0.0f, 10.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_GPUFence* commitFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commitCommandBuffer);
                waveEngine.trackSubmittedFence(commitFence, false);
                waveEngine.pollCompletedReadbacks(waveWorld, true);
            }
            if (std::abs(waveWorld.pendingGpuShiftEastMeters) > 1.0e-6 ||
                std::abs(waveWorld.pendingGpuShiftNorthMeters) > 1.0e-6) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 deferred shift %s commit did not clear pending shift)\n",
                    caseLabel
                );
                return false;
            }

            // 4. Render AFTER GPU shift commits at the EXACT same three poses.
            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 10.0f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = -1.45f;
            double committedAboveLuminance = 0.0;
            std::uint32_t committedAboveDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(committedAboveLuminance, committedAboveDarkPixels)) {
                return false;
            }

            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.95f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = 1.45f;
            double committedSubmergedUpLuminance = 0.0;
            std::uint32_t committedSubmergedUpDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(committedSubmergedUpLuminance, committedSubmergedUpDarkPixels)) {
                return false;
            }

            waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 7.50f, 0.0f};
            waveWorld.cameraState.surfacePitchRadians = -0.35f;
            double committedSubmergedHorizontalLuminance = 0.0;
            std::uint32_t committedSubmergedHorizontalDarkPixels = 0U;
            if (!renderAndMeasureSkyLuminance(
                    committedSubmergedHorizontalLuminance, committedSubmergedHorizontalDarkPixels
                )) {
                return false;
            }

            std::printf(
                "[test-gpu] #127 P2 deferred-shift frame parity (%s +4m): "
                "coldPlain=%.3f/%u | above pending=%.3f/%u vs committed=%.3f/%u | "
                "submergedUp pending=%.3f/%u vs committed=%.3f/%u | "
                "submergedHoriz pending=%.3f/%u vs committed=%.3f/%u\n",
                caseLabel,
                coldPlainBaselineLuminance,
                coldPlainBaselineDarkPixels,
                pendingAboveLuminance,
                pendingAboveDarkPixels,
                committedAboveLuminance,
                committedAboveDarkPixels,
                pendingSubmergedUpLuminance,
                pendingSubmergedUpDarkPixels,
                committedSubmergedUpLuminance,
                committedSubmergedUpDarkPixels,
                pendingSubmergedHorizontalLuminance,
                pendingSubmergedHorizontalDarkPixels,
                committedSubmergedHorizontalLuminance,
                committedSubmergedHorizontalDarkPixels
            );

            const bool hotPlateauContrastOk =
                testTranslucentWaterBasin || (committedAboveLuminance >= coldPlainBaselineLuminance + 30.0);
            if (!hotPlateauContrastOk ||
                pendingAboveDarkPixels > 0U ||
                committedAboveDarkPixels > 0U ||
                std::abs(pendingAboveLuminance - committedAboveLuminance) > 1.0 ||
                pendingSubmergedUpDarkPixels > 0U ||
                committedSubmergedUpDarkPixels > 0U ||
                std::abs(pendingSubmergedUpLuminance - committedSubmergedUpLuminance) > 1.0 ||
                pendingSubmergedHorizontalDarkPixels > 0U ||
                committedSubmergedHorizontalDarkPixels > 0U ||
                std::abs(pendingSubmergedHorizontalLuminance - committedSubmergedHorizontalLuminance) > 1.5) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#127 P2 deferred-shift %s render mismatch between pending and committed frames)\n",
                    caseLabel
                );
                return false;
            }
            return true;
        };

        if (transitionOk) {
            transitionOk =
                verifyDeferredPendingShiftRenderConsistency(false, false, "East-magma") &&
                verifyDeferredPendingShiftRenderConsistency(true, false, "North-magma") &&
                verifyDeferredPendingShiftRenderConsistency(false, true, "East-water");
        }

        // Restore world & GPU surface state cleanly so section 3h stays strictly isolated.
        waveWorld.pendingGpuShiftEastMeters = 0.0;
        waveWorld.pendingGpuShiftNorthMeters = 0.0;
        waveWorld.surfaceAnchor = savedSurfaceAnchor;
        waveWorld.surfaceAnchorGeneration = savedAnchorGeneration;
        waveWorld.currentPlanetState.surfaceAtmosphericPressurePascals = savedAtmosphericPressurePascals;
        if (transitionOk && !savedSurfaceStatesForIsolation.empty()) {
            transitionOk = waveEngine.uploadSurfaceStatesBlocking(savedSurfaceStatesForIsolation);
        }
        }
    }
    if (downloadBuffer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
    if (depthTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTexture);
    if (colorTexture != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTexture);
    transitionRenderer.shutdown();
    if (!transitionOk) {
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 P2 Finding 2 sub-near-plane transition (2cm/5cm/15cm/1.5m @ pitch=1.45): magma+water void=0 (PASS)\n"
    );
    return true;
}

} // namespace derivean::application::test::player_contract::submergence
