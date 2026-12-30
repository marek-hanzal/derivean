// Cohesive GPU test helper header (276 lines): frame capture, isolated 2-pass timing & VRAM benchmark, and
// multi-archetype GI OFF vs GI ON vs GI ON + TAA PNG export helpers for Issue #621 verification.
#pragma once

#include "SurfaceLightingFixtures.hpp"
#include "TemporalAntialiasingTestHelpers.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"

#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "sdf-global-illumination/constant/SdfGlobalIlluminationSettings.hpp"
#include "sdf-global-illumination/service/SdfGlobalIlluminationRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::application::test::sdfGlobalIlluminationTest {

struct SdfGlobalIlluminationTimingMeasurement {
    double isolatedStaticPassMilliseconds = 0.0;
    double isolatedTemporalPassMilliseconds = 0.0;
    double fullFrameDisabledMilliseconds = 0.0;
    double fullFrameEnabledMilliseconds = 0.0;
    std::size_t allocatedGpuBytes = 0U;
};

[[nodiscard]] inline double computeMedianDouble(std::vector<double> samples) noexcept {
    if (samples.empty()) {
        return 0.0;
    }
    std::sort(samples.begin(), samples.end());
    return samples[samples.size() / 2U];
}

[[nodiscard]] inline PresentedFrame::Surface renderSdfGlobalIlluminationFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, float aspectRatio,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief& relief,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    PresentedFrame::Surface image =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                     planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    surfaceRenderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] inline bool verifyAllPixelsFinite(const SDL_Surface& surface) noexcept {
    if (surface.pixels == nullptr || surface.w <= 0 || surface.h <= 0) {
        return false;
    }
    const PatchColorStatistics statistics = measureSurfacePatchColor(surface, 0, 0, surface.w, surface.h);
    return std::isfinite(statistics.meanRed) && std::isfinite(statistics.meanGreen) &&
           std::isfinite(statistics.meanBlue) && std::isfinite(statistics.meanLuminance);
}

[[nodiscard]] inline bool measureSdfGlobalIlluminationTimingAndVram(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, const render::world::SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief& relief, render::world::PlanetSurfaceDrawOptions baseOptions,
    std::uint32_t widthPixels, std::uint32_t heightPixels, SdfGlobalIlluminationTimingMeasurement& measurementOut) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }
    const SDL_GPUTextureCreateInfo targetDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* benchmarkTarget = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &targetDescription);
    if (benchmarkTarget == nullptr) {
        return false;
    }

    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    baseOptions.depthTargetWidthPixels = widthPixels;
    baseOptions.depthTargetHeightPixels = heightPixels;

    const auto benchmarkFullFrames = [&](bool globalIlluminationEnabled, bool temporalEnabled) -> double {
        render::world::PlanetSurfaceDrawOptions options = baseOptions;
        options.sdfGlobalIlluminationEnabled = globalIlluminationEnabled;
        options.temporalAntialiasingEnabled = temporalEnabled;
        std::vector<double> samples;
        constexpr std::uint32_t warmupFrames = 3U;
        constexpr std::uint32_t measuredFrames = 10U;
        samples.reserve(measuredFrames);
        for (std::uint32_t frameIndex = 0U; frameIndex < warmupFrames + measuredFrames; ++frameIndex) {
            const auto started = std::chrono::steady_clock::now();
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                break;
            }
            const bool drawn = surfaceRenderer.draw(commandBuffer, benchmarkTarget, depthTarget, skyTextures, explorer,
                                                    planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
            SDL_GPUFence* fence = drawn ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            if (fence == nullptr) {
                if (!drawn) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
                surfaceRenderer.finishSubmission(false);
                break;
            }
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            surfaceRenderer.finishSubmission(true);
            if (frameIndex >= warmupFrames) {
                samples.push_back(
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
            }
        }
        return computeMedianDouble(std::move(samples));
    };

    measurementOut.fullFrameDisabledMilliseconds = benchmarkFullFrames(false, false);
    measurementOut.fullFrameEnabledMilliseconds = benchmarkFullFrames(true, true);
    measurementOut.allocatedGpuBytes = surfaceRenderer.sdfGlobalIlluminationAllocatedGpuBytes();

    // Isolated GPU execution benchmark of Pass 1 (TraceSdfGlobalIllumination) + Pass 2 (FilterSdfGlobalIllumination)
    // back-to-back in one command buffer against populated Band A SDF bricks, Visibility Buffer, and #620 motion!
    render::sdfGlobalIllumination::SdfGlobalIlluminationRenderer isolatedRenderer{};
    if (isolatedRenderer.initialize(graphicsDevice)) {
        const auto view = engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, &relief);
        const glm::dvec3 viewUp = glm::cross(view.right, view.look);
        constexpr float verticalFieldOfViewRadians = 62.0f * std::numbers::pi_v<float> / 180.0f;
        const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
        const auto cameraFrame = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            view, viewUp, verticalFieldOfViewRadians, aspectRatio, 0.06f, farPlaneMeters, widthPixels, heightPixels,
            std::nullopt, {0.0f, 0.0f}, {0.0f, 0.0f});
        render::world::PlanetSurfaceUniforms surfaceUniforms =
            render::world::buildPlanetSurfaceUniforms(explorer, view, viewUp, planetRadiusMeters, aspectRatio,
                                                      verticalFieldOfViewRadians, skyLayout, baseOptions, 1.0f);
        surfaceUniforms.surfaceClipmap = surfaceRenderer.surfaceLightingClipmap().uniforms();

        const auto runBatch = [&](std::uint32_t iterationCount, bool withTemporal) -> double {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return 0.0;
            }
            render::temporalAntialiasing::TemporalAntialiasingPreparedFrame temporalFrame{};
            temporalFrame.active = withTemporal;
            temporalFrame.resetHistory = false;
            temporalFrame.accumulatedHistoryFrameCount = 8U;
            const auto started = std::chrono::steady_clock::now();
            bool recorded = true;
            for (std::uint32_t iteration = 0U; iteration < iterationCount; ++iteration) {
                recorded &= isolatedRenderer.recordPasses(
                    commandBuffer, surfaceRenderer.visibilityBufferRenderer().resources(), cameraFrame, surfaceUniforms,
                    surfaceRenderer.sparseSignedDistanceRenderer(), &surfaceRenderer.surfaceLightingClipmap(),
                    temporalFrame, withTemporal ? &surfaceRenderer.temporalAntialiasingRenderer() : nullptr);
                isolatedRenderer.finishSubmission(true);
            }
            SDL_GPUFence* fence = recorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            if (fence == nullptr) {
                if (!recorded) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
                return 0.0;
            }
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            const double totalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            return totalMilliseconds / static_cast<double>(iterationCount);
        };

        // Warm GPU clocks and commit initial history slot before timing steady-state static & temporal GI passes.
        static_cast<void>(runBatch(8U, false));
        static_cast<void>(runBatch(8U, true));
        std::vector<double> staticSamples;
        std::vector<double> temporalSamples;
        staticSamples.reserve(5U);
        temporalSamples.reserve(5U);
        for (int trial = 0; trial < 5; ++trial) {
            staticSamples.push_back(runBatch(24U, false));
            temporalSamples.push_back(runBatch(24U, true));
        }
        measurementOut.isolatedStaticPassMilliseconds = computeMedianDouble(std::move(staticSamples));
        measurementOut.isolatedTemporalPassMilliseconds = computeMedianDouble(std::move(temporalSamples));
        isolatedRenderer.release();
    }

    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkTarget);
    return measurementOut.allocatedGpuBytes > 0U && measurementOut.isolatedTemporalPassMilliseconds > 0.0;
}

inline void captureSdfGlobalIlluminationComparisonSet(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint32_t widthPixels, std::uint32_t heightPixels,
    const std::filesystem::path& captureDirectory, const char* archetypeName, std::size_t poseIndex,
    const char* outputPrefix, std::uint64_t landingGeneration) {
    surfaceRenderer.setSurfaceLandingGeneration(landingGeneration);
    engine::surfaceExplorer::SurfaceExplorer explorer = temporalTest::makeTemporalTestExplorer();
    const ShowcaseArchetypeFixture fixture = buildShowcaseReliefForArchetype(archetypeName, explorer);
    if (poseIndex >= fixture.poses.size()) {
        return;
    }
    const ShowcaseCameraPose& pose = fixture.poses[poseIndex];
    explorer.chartMeters = pose.chartMeters;
    explorer.altitudeMeters = pose.altitudeMeters;
    explorer.yawRadians = pose.yawRadians;
    explorer.pitchRadians = pose.pitchRadians;
    const glm::dvec3 sunDirectionWorld =
        glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                       explorer.south * pose.sunDirectionLocal.z);
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    render::world::PlanetSurfaceDrawOptions disabledOptions = baseOptions;
    disabledOptions.sdfGlobalIlluminationEnabled = false;
    disabledOptions.temporalAntialiasingEnabled = false;
    PresentedFrame::Surface disabledImage{nullptr, SDL_DestroySurface};
    for (int pass = 0; pass < 2; ++pass) {
        disabledImage = renderSdfGlobalIlluminationFrame(graphicsDevice, surfaceRenderer, skyTextures, depthTarget,
                                                         explorer, fixture.planetRadiusMeters, aspectRatio, skyLayout,
                                                         fixture.relief, disabledOptions, widthPixels, heightPixels);
    }

    render::world::PlanetSurfaceDrawOptions enabledOptions = baseOptions;
    enabledOptions.sdfGlobalIlluminationEnabled = true;
    enabledOptions.temporalAntialiasingEnabled = false;
    PresentedFrame::Surface enabledImage{nullptr, SDL_DestroySurface};
    for (int pass = 0; pass < 2; ++pass) {
        enabledImage = renderSdfGlobalIlluminationFrame(graphicsDevice, surfaceRenderer, skyTextures, depthTarget,
                                                        explorer, fixture.planetRadiusMeters, aspectRatio, skyLayout,
                                                        fixture.relief, enabledOptions, widthPixels, heightPixels);
    }

    render::world::PlanetSurfaceDrawOptions temporalEnabledOptions = baseOptions;
    temporalEnabledOptions.sdfGlobalIlluminationEnabled = true;
    temporalEnabledOptions.temporalAntialiasingEnabled = true;
    PresentedFrame::Surface temporalEnabledImage{nullptr, SDL_DestroySurface};
    for (int frameIndex = 0; frameIndex < 12; ++frameIndex) {
        temporalEnabledImage = renderSdfGlobalIlluminationFrame(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget, explorer, fixture.planetRadiusMeters,
            aspectRatio, skyLayout, fixture.relief, temporalEnabledOptions, widthPixels, heightPixels);
    }

    if (disabledImage) {
        SDL_SavePNG(disabledImage.get(),
                    (captureDirectory / (std::string(outputPrefix) + "_gi_off.png")).string().c_str());
    }
    if (enabledImage) {
        SDL_SavePNG(enabledImage.get(),
                    (captureDirectory / (std::string(outputPrefix) + "_gi_on.png")).string().c_str());
    }
    if (temporalEnabledImage) {
        SDL_SavePNG(temporalEnabledImage.get(),
                    (captureDirectory / (std::string(outputPrefix) + "_gi_on_taa.png")).string().c_str());
    }
}

} // namespace derivean::application::test::sdfGlobalIlluminationTest
