#pragma once

#include "SolarOpticsCapture.hpp"
#include "SolarOpticsSampling.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::application::test {

// Measures steady-state 1440x900 GPU frame cost for both orbital globe space sky and 3D planet
// surface night sky (budget < 0.95 ms/frame) plus verifies a J2000 constellation star (Alnilam)
// renders crisply inside PlanetSurfaceSky.frag.slang.
inline bool verifyDeluxeSkyFrameBudgetAndSurfaceStar(render::device::GraphicsDevice& headless,
                                                     SDL_GPUGraphicsPipeline* orbitalPipeline,
                                                     const render::world::SpaceSkyTextures& skyTextures,
                                                     render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                                     const render::world::SpaceSkyLayout& modernLayout,
                                                     const render::world::SpaceSkyLayout& nightLayout,
                                                     const glm::dvec3& alnilamWorldDirection) {
    constexpr std::uint32_t benchmarkWidthPixels = 1440U;
    constexpr std::uint32_t benchmarkHeightPixels = 900U;
    constexpr double maximumColdClockWarmupMilliseconds = 3500.0;
    constexpr int measuredBatchCount = 3;
    constexpr int measuredFrameCount = 60;
    const auto benchmarkCamera =
        makeSpaceCameraLookingAt(alnilamWorldDirection, 62.0f * std::numbers::pi_v<float> / 180.0f);
    PresentedFrame benchmarkFrame;
    auto* device = headless.deviceHandle();
    auto* renderTarget =
        benchmarkFrame.prepare(device, headless.swapchainFormat(), benchmarkWidthPixels, benchmarkHeightPixels);
    if (renderTarget == nullptr) {
        return false;
    }

    const float aspectRatio = static_cast<float>(benchmarkWidthPixels) / static_cast<float>(benchmarkHeightPixels);
    const auto runBatchedOrbitalFrames = [&](int frameCount, double& elapsedMilliseconds) {
        const auto started = std::chrono::steady_clock::now();
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        bool drawnAll = true;
        for (int frameIndex = 0; frameIndex < frameCount && drawnAll; ++frameIndex) {
            drawnAll &= render::world::drawThermalGlobe(commandBuffer, renderTarget, orbitalPipeline, skyTextures,
                                                        storageBuffers, benchmarkCamera, aspectRatio, 0.0f, 0.0f,
                                                        modernLayout, std::nullopt, nullptr,
                                                        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface,
                                                        false, engine::camera::VectorOverlayMode::None, false);
        }
        auto* fence = drawnAll ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
        if (!drawnAll) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        storageBuffers.finishSubmission(fence != nullptr);
        if (fence == nullptr) {
            return false;
        }
        SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        return true;
    };

    bool orbitalBatchSucceeded = true;
    const auto orbitalWarmupStarted = std::chrono::steady_clock::now();
    for (int batchIndex = 0; orbitalBatchSucceeded; ++batchIndex) {
        double warmupMilliseconds = 0.0;
        orbitalBatchSucceeded &= runBatchedOrbitalFrames(30, warmupMilliseconds);
        const double totalWarmupMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - orbitalWarmupStarted).count();
        if ((batchIndex >= 1 && (warmupMilliseconds / 30.0) < 0.50) ||
            totalWarmupMilliseconds >= maximumColdClockWarmupMilliseconds) {
            break;
        }
    }
    double orbitalMillisecondsPerFrame = std::numeric_limits<double>::infinity();
    for (int batchIndex = 0; batchIndex < measuredBatchCount && orbitalBatchSucceeded; ++batchIndex) {
        double batchTotalMilliseconds = 0.0;
        orbitalBatchSucceeded &= runBatchedOrbitalFrames(measuredFrameCount, batchTotalMilliseconds);
        orbitalMillisecondsPerFrame =
            std::min(orbitalMillisecondsPerFrame, batchTotalMilliseconds / static_cast<double>(measuredFrameCount));
    }

    double surfaceSkyMillisecondsPerFrame = 0.0;
    bool surfaceConstellationPassed = false;
    {
        render::world::PlanetSurfaceRenderer surfaceRenderer;
        if (surfaceRenderer.initialize(headless)) {
            const glm::dvec3 referenceAxis =
                std::abs(alnilamWorldDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
            const glm::dvec3 eastAxis = glm::normalize(glm::cross(referenceAxis, alnilamWorldDirection));
            const glm::dvec3 perpendicularUp = glm::normalize(glm::cross(eastAxis, alnilamWorldDirection));
            constexpr double pitchRadians = 0.52;
            const glm::dvec3 surfaceUp = glm::normalize(alnilamWorldDirection * std::sin(pitchRadians) +
                                                        perpendicularUp * std::cos(pitchRadians));
            engine::surfaceExplorer::SurfaceExplorer explorer{};
            explorer.east = eastAxis;
            explorer.up = surfaceUp;
            explorer.south = glm::normalize(glm::cross(eastAxis, surfaceUp));
            explorer.flying = true;
            explorer.altitudeMeters = 8.0;
            explorer.yawRadians = 0.0;
            explorer.pitchRadians = pitchRadians;
            engine::surfaceExplorer::SurfaceChunkStream stream{};
            engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
            render::world::PlanetSurfaceDrawOptions options{};
            options.daylightEnabled = true;
            options.surfaceAtmosphericPressureScale = 0.0f;
            options.exposureAdaptationDeltaSeconds = 0.0f;

            SDL_GPUTexture* probeDepthTarget = headless.prepareDepthTarget(320U, 200U);
            const auto surfaceImage =
                probeDepthTarget != nullptr
                    ? readGpuImage(headless, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                                   [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                       return surfaceRenderer.draw(commands, colorTarget, probeDepthTarget, skyTextures,
                                                                   explorer, stream, 6'371'000.0, 320.0f / 200.0f,
                                                                   nightLayout, nullptr, options);
                                   })
                    : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            surfaceRenderer.finishSubmission(static_cast<bool>(surfaceImage));
            if (surfaceImage) {
                const PixelRgbSample surfaceCore = sampleBoxRgb(*surfaceImage, 160, 100, 1);
                const double surfaceRing = sampleAnnulusMeanLuminance(*surfaceImage, 160, 100, 10.0, 20.0);
                surfaceConstellationPassed =
                    (surfaceCore.luminance > 55.0) && (surfaceCore.luminance - surfaceRing > 35.0);
                std::printf("[deluxe-sky-probe] surface-3d alnilam core=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) "
                            "ring=%.1f pass=%d\n",
                            surfaceCore.red, surfaceCore.green, surfaceCore.blue, surfaceCore.luminance, surfaceRing,
                            surfaceConstellationPassed ? 1 : 0);
            }

            SDL_GPUTexture* benchmarkDepthTarget =
                headless.prepareDepthTarget(benchmarkWidthPixels, benchmarkHeightPixels);
            if (benchmarkDepthTarget != nullptr) {
                engine::surfaceExplorer::SurfaceChunkStream emptySkyStream{};
                const auto runBatchedSurfaceFrames = [&](int frameCount, double& elapsedMilliseconds) {
                    auto* surfaceCommandBuffer = SDL_AcquireGPUCommandBuffer(device);
                    if (surfaceCommandBuffer == nullptr) {
                        return false;
                    }
                    const auto surfaceStarted = std::chrono::steady_clock::now();
                    bool surfaceDrawnAll = true;
                    for (int frameIndex = 0; frameIndex < frameCount && surfaceDrawnAll; ++frameIndex) {
                        surfaceDrawnAll &= surfaceRenderer.draw(
                            surfaceCommandBuffer, renderTarget, benchmarkDepthTarget, skyTextures, explorer,
                            emptySkyStream, 6'371'000.0, aspectRatio, modernLayout, nullptr, options);
                    }
                    auto* surfaceFence =
                        surfaceDrawnAll ? SDL_SubmitGPUCommandBufferAndAcquireFence(surfaceCommandBuffer) : nullptr;
                    if (!surfaceDrawnAll) {
                        SDL_CancelGPUCommandBuffer(surfaceCommandBuffer);
                    }
                    surfaceRenderer.finishSubmission(surfaceFence != nullptr);
                    if (surfaceFence == nullptr) {
                        return false;
                    }
                    SDL_WaitForGPUFences(device, true, &surfaceFence, 1U);
                    SDL_ReleaseGPUFence(device, surfaceFence);
                    elapsedMilliseconds =
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - surfaceStarted)
                            .count();
                    return true;
                };

                bool surfaceBatchSucceeded = true;
                const auto surfaceWarmupStarted = std::chrono::steady_clock::now();
                for (int batchIndex = 0; surfaceBatchSucceeded; ++batchIndex) {
                    double surfaceWarmupMilliseconds = 0.0;
                    surfaceBatchSucceeded &= runBatchedSurfaceFrames(30, surfaceWarmupMilliseconds);
                    const double totalSurfaceWarmupMilliseconds =
                        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                                  surfaceWarmupStarted)
                            .count();
                    if ((batchIndex >= 1 && (surfaceWarmupMilliseconds / 30.0) < 0.85) ||
                        totalSurfaceWarmupMilliseconds >= maximumColdClockWarmupMilliseconds) {
                        break;
                    }
                }
                double bestSurfaceMilliseconds = std::numeric_limits<double>::infinity();
                for (int batchIndex = 0; batchIndex < measuredBatchCount && surfaceBatchSucceeded; ++batchIndex) {
                    double surfaceBatchMilliseconds = 0.0;
                    surfaceBatchSucceeded &= runBatchedSurfaceFrames(measuredFrameCount, surfaceBatchMilliseconds);
                    bestSurfaceMilliseconds = std::min(
                        bestSurfaceMilliseconds, surfaceBatchMilliseconds / static_cast<double>(measuredFrameCount));
                }
                if (surfaceBatchSucceeded) {
                    surfaceSkyMillisecondsPerFrame = bestSurfaceMilliseconds;
                }
            }
            surfaceRenderer.release();
        }
    }

    const bool performancePassed = orbitalBatchSucceeded && surfaceConstellationPassed &&
                                   (orbitalMillisecondsPerFrame < 0.95) && (surfaceSkyMillisecondsPerFrame < 0.95);
    std::printf("[deluxe-sky-probe] sky_1440x900_gpu orbital=%.3f ms/frame surfaceSky=%.3f ms/frame "
                "(budget < 0.950 ms) pass=%d\n",
                orbitalMillisecondsPerFrame, surfaceSkyMillisecondsPerFrame, performancePassed ? 1 : 0);
    return performancePassed;
}

} // namespace derivean::application::test
