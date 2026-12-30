#pragma once

#include "SurfaceLightingFixtures.hpp"
#include "TemporalAntialiasingTestHelpers.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/packing.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test::temporalTest {

struct WaterMotionVerificationResult {
    bool passed = false;
    double centerLinearDepthMeters = 0.0;
    double measuredMotionPixelsX = 0.0;
    double measuredMotionPixelsY = 0.0;
    double expectedMotionPixelsX = 0.0;
    double meanLuminanceOff = 0.0;
    double meanLuminanceOn = 0.0;
    double meanGradientOff = 0.0;
    double meanGradientOn = 0.0;
    bool partialViewportExteriorClean = false;
};

[[nodiscard]] inline bool downloadSingleHalfResolutionTexel(render::device::GraphicsDevice& graphicsDevice,
                                                            SDL_GPUTexture* texture, SDL_GPUTextureFormat format,
                                                            std::uint32_t texelX, std::uint32_t texelY,
                                                            float& channelZeroOut, float& channelOneOut) noexcept {
    SDL_GPUDevice* const device = graphicsDevice.deviceHandle();
    if (device == nullptr || texture == nullptr) {
        return false;
    }
    const std::uint32_t bytesPerPixel =
        static_cast<std::uint32_t>(render::temporalAntialiasing::temporalTextureBytesPerPixel(format));
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                              std::max(bytesPerPixel, 16U), 0U};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
    if (transferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTextureRegion sourceRegion{texture, 0U, 0U, texelX, texelY, 0U, 1U, 1U, 1U};
    const SDL_GPUTextureTransferInfo destinationInfo{transferBuffer, 0U, 1U, 1U};
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);

    const void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    bool decoded = false;
    if (mapped != nullptr) {
        if (format == SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT || format == SDL_GPU_TEXTUREFORMAT_R16_FLOAT) {
            std::uint16_t rawHalfWords[2U]{};
            const std::size_t copySize = (format == SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT) ? 4U : 2U;
            std::memcpy(rawHalfWords, mapped, copySize);
            channelZeroOut = glm::unpackHalf1x16(rawHalfWords[0U]);
            channelOneOut =
                (format == SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT) ? glm::unpackHalf1x16(rawHalfWords[1U]) : 0.0f;
            decoded = true;
        } else if (format == SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT || format == SDL_GPU_TEXTUREFORMAT_R32_FLOAT) {
            float rawFloatWords[2U]{};
            const std::size_t copySize = (format == SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT) ? 8U : 4U;
            std::memcpy(rawFloatWords, mapped, copySize);
            channelZeroOut = rawFloatWords[0U];
            channelOneOut = (format == SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT) ? rawFloatWords[1U] : 0.0f;
            decoded = true;
        }
        SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return decoded;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildDeepLiquidOceanTemporalRelief(
    double planetRadiusMeters) {
    using namespace engine::surfaceExplorer;
    const auto sphereGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = sphereGrid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = sphereGrid;
    planetary->planetSeed = 620U;
    planetary->referenceRadiusMeters = planetRadiusMeters;
    planetary->interpolateDelaunay = true;
    planetary->cellElevationsMeters.assign(cellCount, -2000.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-2000.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.08f, 0.08f, 0.07f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2000.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 1.8f);
    planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 8.0f);
    planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 1.0f);
    planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(-2000.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 620U;
    relief.sourceMatterRevision = 620U;
    relief.baseRevision = 620U;
    relief.revision = 620U;
    return relief;
}

[[nodiscard]] inline WaterMotionVerificationResult verifyDeepOceanTranslationAndSubViewport(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    WaterMotionVerificationResult result{};
    constexpr double planetRadiusMeters = 6'371'000.0;
    constexpr double altitudeMeters = 18.0;
    constexpr double downwardPitchRadians = -0.70;
    constexpr double lateralStepMeters = 1.5;
    constexpr float verticalFieldOfViewRadians = 62.0f * 3.14159265f / 180.0f;
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    const engine::surfaceExplorer::SurfaceRelief oceanRelief = buildDeepLiquidOceanTemporalRelief(planetRadiusMeters);
    engine::surfaceExplorer::SurfaceExplorer oceanExplorer = makeTemporalTestExplorer();
    oceanExplorer.altitudeMeters = altitudeMeters;
    oceanExplorer.yawRadians = 0.0;
    oceanExplorer.pitchRadians = downwardPitchRadians;
    oceanExplorer.chartMeters = {0.0, 0.0};
    const glm::dvec3 sunDirectionWorld =
        glm::normalize(oceanExplorer.up * 0.62 + oceanExplorer.east * 0.56 - oceanExplorer.south * 0.55);
    const render::world::SpaceSkyLayout oceanSky = makeDirectionalSunSkyLayout(sunDirectionWorld);

    surfaceRenderer.setSurfaceLandingGeneration(6201U);
    render::world::PlanetSurfaceDrawOptions offOptions = baseOptions;
    offOptions.temporalAntialiasingEnabled = false;
    render::world::PlanetSurfaceDrawOptions onOptions = baseOptions;
    onOptions.temporalAntialiasingEnabled = true;

    const auto drawOceanFrame = [&](const engine::surfaceExplorer::SurfaceExplorer& pose,
                                    const render::world::PlanetSurfaceDrawOptions& options) {
        PresentedFrame::Surface frame = readGpuImage(
            graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
            [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures, pose, planetRadiusMeters,
                                            aspectRatio, oceanSky, &oceanRelief, options);
            });
        surfaceRenderer.finishSubmission(static_cast<bool>(frame));
        return frame;
    };

    PresentedFrame::Surface offTranslatedFrame{nullptr, SDL_DestroySurface};
    for (int step = 0; step < 6; ++step) {
        oceanExplorer.chartMeters = {static_cast<double>(step) * lateralStepMeters, 0.0};
        offTranslatedFrame = drawOceanFrame(oceanExplorer, offOptions);
    }

    PresentedFrame::Surface onTranslatedFrame{nullptr, SDL_DestroySurface};
    for (int step = 0; step < 6; ++step) {
        oceanExplorer.chartMeters = {static_cast<double>(step) * lateralStepMeters, 0.0};
        onTranslatedFrame = drawOceanFrame(oceanExplorer, onOptions);
    }
    if (!offTranslatedFrame || !onTranslatedFrame) {
        return result;
    }

    const auto& temporalRenderer = surfaceRenderer.temporalAntialiasingRenderer();
    const auto& resources = temporalRenderer.resources();
    const std::uint32_t centerHalfX = resources.halfWidthPixels / 2U;
    const std::uint32_t centerHalfY = resources.halfHeightPixels / 2U;
    float velocityU = 0.0f;
    float velocityV = 0.0f;
    float centerDepth = 0.0f;
    float unusedChannel = 0.0f;
    const bool downloadedVelocity =
        downloadSingleHalfResolutionTexel(graphicsDevice, temporalRenderer.motionVectorTexture(),
                                          resources.motionVectorFormat, centerHalfX, centerHalfY, velocityU, velocityV);
    const bool downloadedDepth = downloadSingleHalfResolutionTexel(
        graphicsDevice, temporalRenderer.currentHalfResolutionLinearDepthTexture(),
        resources.halfResolutionLinearDepthFormat, centerHalfX, centerHalfY, centerDepth, unusedChannel);

    const double expectedWaterRayDistanceMeters = altitudeMeters / std::sin(-downwardPitchRadians);
    const double focalLength = 1.0 / std::tan(0.5 * static_cast<double>(verticalFieldOfViewRadians));
    result.expectedMotionPixelsX = 0.5 * (lateralStepMeters / expectedWaterRayDistanceMeters) *
                                   (focalLength / static_cast<double>(aspectRatio)) * static_cast<double>(widthPixels);
    result.centerLinearDepthMeters = static_cast<double>(centerDepth);
    result.measuredMotionPixelsX = static_cast<double>(velocityU) * static_cast<double>(widthPixels);
    result.measuredMotionPixelsY = static_cast<double>(velocityV) * static_cast<double>(heightPixels);

    const auto offMetrics = measureSurfaceImageMetrics(*offTranslatedFrame, 160, 140, 960, 460);
    const auto onMetrics = measureSurfaceImageMetrics(*onTranslatedFrame, 160, 140, 960, 460);
    result.meanLuminanceOff = offMetrics.meanLuminance;
    result.meanLuminanceOn = onMetrics.meanLuminance;
    result.meanGradientOff = offMetrics.meanGradientMagnitude;
    result.meanGradientOn = onMetrics.meanGradientMagnitude;

    // Verify partial SDL_Rect sub-viewport safety: clean resolve inside inset viewport and zero exterior bleed.
    render::world::PlanetSurfaceDrawOptions insetOptions = onOptions;
    insetOptions.viewport = SDL_Rect{160, 90, 640, 360};
    PresentedFrame::Surface insetFrame{nullptr, SDL_DestroySurface};
    for (int step = 0; step < 3; ++step) {
        insetFrame = drawOceanFrame(oceanExplorer, insetOptions);
    }
    if (insetFrame) {
        const auto exteriorMetrics = measureSurfaceImageMetrics(*insetFrame, 4, 4, 120, 70);
        const auto interiorMetrics = measureSurfaceImageMetrics(*insetFrame, 240, 180, 320, 180);
        result.partialViewportExteriorClean =
            exteriorMetrics.meanLuminance < 8.0 && interiorMetrics.meanLuminance > 10.0;
    }

    const double relativeLuminanceDrift =
        std::abs(result.meanLuminanceOn - result.meanLuminanceOff) / std::max(result.meanLuminanceOff, 1.0);
    const bool depthMatchesWaterSurface =
        downloadedDepth && result.centerLinearDepthMeters > 10.0 && result.centerLinearDepthMeters < 60.0;
    const bool motionMatchesWaterSurface =
        downloadedVelocity && std::abs(result.measuredMotionPixelsX - result.expectedMotionPixelsX) < 7.0 &&
        std::abs(result.measuredMotionPixelsY) < 4.5;
    const bool visualStabilityOk = result.meanLuminanceOn > 10.0 && relativeLuminanceDrift < 0.08 &&
                                   result.meanGradientOn >= result.meanGradientOff * 0.65;
    result.passed = depthMatchesWaterSurface && motionMatchesWaterSurface && visualStabilityOk &&
                    result.partialViewportExteriorClean;
    return result;
}

} // namespace derivean::application::test::temporalTest
