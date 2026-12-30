#pragma once

#include "CascadeShadowsAndOcclusionTestHelpers.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline double measureStandaloneOcclusionGpuMilliseconds(render::device::GraphicsDevice& graphicsDevice,
                                                                      const OffscreenGpuReadbackTarget& target,
                                                                      SDL_GPUBuffer* visibilityDepthBuffer,
                                                                      std::uint32_t widthPixels,
                                                                      std::uint32_t heightPixels,
                                                                      float aspectRatio) noexcept {
    if (visibilityDepthBuffer == nullptr) {
        return 0.0;
    }
    render::world::ScreenSpaceAmbientOcclusion standaloneOcclusion;
    if (!standaloneOcclusion.initialize(graphicsDevice)) {
        return 0.0;
    }
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    std::vector<double> occlusionGpuSamples;
    for (int iteration = 0; iteration < 25; ++iteration) {
        SDL_GPUCommandBuffer* occlusionCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (occlusionCommands == nullptr) {
            break;
        }
        const bool dispatched = standaloneOcclusion.computeOcclusionFromVisibilityDepth(
            occlusionCommands, visibilityDepthBuffer, widthPixels, heightPixels, std::nullopt, verticalFieldOfView,
            aspectRatio, 0.06f, farPlaneMeters);
        if (!dispatched) {
            SDL_CancelGPUCommandBuffer(occlusionCommands);
            break;
        }
        double gpuMilliseconds = 0.0;
        if (!target.submitAndWait(occlusionCommands, &gpuMilliseconds)) {
            break;
        }
        if (iteration >= 5) {
            occlusionGpuSamples.push_back(gpuMilliseconds);
        }
    }
    standaloneOcclusion.release();
    if (occlusionGpuSamples.empty()) {
        return 0.0;
    }
    std::ranges::sort(occlusionGpuSamples);
    return occlusionGpuSamples[occlusionGpuSamples.size() / 2U];
}

[[nodiscard]] inline bool verifyRealTime1280x720FrameBudget(render::device::GraphicsDevice& graphicsDevice,
                                                            render::world::PlanetSurfaceRenderer& renderer,
                                                            const render::world::SpaceSkyTextures& skyTextures) {
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    OffscreenGpuReadbackTarget target;
    if (!target.initialize(graphicsDevice, widthPixels, heightPixels, true)) {
        return false;
    }

    const auto explorer = makeTestSurfaceExplorer(true, 18.0, 0.45, -0.28, {0.0, 0.0});
    const auto relief =
        buildSyntheticSurfaceRelief(explorer, cascadeTestPlanetRadiusMeters, 2.0, 128U, 931U,
                                    [](double eastMeters, double southMeters, double& elevationMetersOut,
                                       float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                        elevationMetersOut =
                                            8.0 * std::sin(eastMeters * 0.07) * std::cos(southMeters * 0.06) +
                                            2.5 * std::sin((eastMeters + southMeters) * 0.22);
                                        temperatureKelvinOut = 285.0f;
                                        matteAlbedoOut = {0.26f, 0.24f, 0.21f};
                                    });
    const glm::dvec3 daySun = glm::normalize(explorer.east * 0.75 + explorer.up * 0.55 + explorer.south * 0.36);
    const auto daySky = makeDirectionalSunSkyLayout(daySun);
    const auto darkNightSky = makeDirectionalSunSkyLayout(-explorer.up);

    std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance> boulders;
    for (int index = 0; index < 16; ++index) {
        const double angle = static_cast<double>(index) * (2.0 * std::numbers::pi / 16.0);
        const double radius = 12.0 + 4.0 * static_cast<double>(index % 4);
        boulders.push_back(makeTestBoulderInstance(std::cos(angle) * radius, 4.0, std::sin(angle) * radius, 2.6f,
                                                   static_cast<std::uint32_t>(index + 1)));
    }
    const auto options = makeCascadeTestDrawOptions(1.0f, boulders, widthPixels, heightPixels);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    const auto sampleMedianFrameMilliseconds = [&](const render::world::SpaceSkyLayout& skyLayout, int warmupFrames,
                                                   int measuredFrames, double& shadowEncodeMeanOut,
                                                   double& prepassEncodeMeanOut, double& occlusionEncodeMeanOut,
                                                   double& medianMillisecondsOut) -> bool {
        std::vector<double> samples;
        samples.reserve(static_cast<std::size_t>(measuredFrames));
        shadowEncodeMeanOut = prepassEncodeMeanOut = occlusionEncodeMeanOut = 0.0;
        for (int frameIndex = 0; frameIndex < warmupFrames + measuredFrames; ++frameIndex) {
            SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commands == nullptr) {
                return false;
            }
            const auto started = std::chrono::steady_clock::now();
            const bool drawn =
                renderer.draw(commands, target.colorTexture(), target.depthTexture(), skyTextures, explorer,
                              cascadeTestPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options);
            if (!drawn) {
                SDL_CancelGPUCommandBuffer(commands);
                renderer.finishSubmission(false);
                return false;
            }
            bool submitted = false;
            const bool completed = target.submitAndWait(commands, nullptr, &submitted);
            renderer.finishSubmission(submitted);
            if (!completed) {
                return false;
            }
            if (frameIndex >= warmupFrames) {
                samples.push_back(
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
                shadowEncodeMeanOut += renderer.lastShadowPassEncodeMilliseconds();
                prepassEncodeMeanOut += renderer.lastDepthPrepassEncodeMilliseconds();
                occlusionEncodeMeanOut += renderer.lastScreenSpaceOcclusionEncodeMilliseconds();
            }
        }
        std::ranges::sort(samples);
        medianMillisecondsOut = samples[samples.size() / 2U];
        const double inverseCount = 1.0 / static_cast<double>(samples.size());
        shadowEncodeMeanOut *= inverseCount;
        prepassEncodeMeanOut *= inverseCount;
        occlusionEncodeMeanOut *= inverseCount;
        return true;
    };

    double medianDayMilliseconds = 0.0;
    double shadowEncodeMean = 0.0;
    double prepassEncodeMean = 0.0;
    double occlusionEncodeMean = 0.0;
    if (!sampleMedianFrameMilliseconds(daySky, 12, 30, shadowEncodeMean, prepassEncodeMean, occlusionEncodeMean,
                                       medianDayMilliseconds)) {
        return false;
    }
    const double medianOcclusionGpuMilliseconds = measureStandaloneOcclusionGpuMilliseconds(
        graphicsDevice, target, renderer.visibilityBufferRenderer().visibilityDepthBuffer(), widthPixels, heightPixels,
        aspectRatio);

    double medianNightMilliseconds = 0.0;
    double unusedShadow = 0.0;
    double unusedPrepass = 0.0;
    double unusedOcclusion = 0.0;
    if (!sampleMedianFrameMilliseconds(darkNightSky, 5, 20, unusedShadow, unusedPrepass, unusedOcclusion,
                                       medianNightMilliseconds)) {
        return false;
    }

    const double framesPerSecond = medianDayMilliseconds > 0.0 ? (1000.0 / medianDayMilliseconds) : 0.0;
    std::printf("[cascade-shadows-and-occlusion] budget-1280x720 median=%.2f ms (%.1f framesPerSecond) | "
                "nightNoShadowsMedian=%.2f ms shadowDelta=%.2f ms occlusionGpuMedian=%.2f ms | "
                "shadowEncode=%.3f ms prepassEncode=%.3f ms occlusionEncode=%.3f ms\n",
                medianDayMilliseconds, framesPerSecond, medianNightMilliseconds,
                std::max(0.0, medianDayMilliseconds - medianNightMilliseconds), medianOcclusionGpuMilliseconds,
                shadowEncodeMean, prepassEncodeMean, occlusionEncodeMean);
    return medianDayMilliseconds < 16.6;
}

} // namespace derivean::application::test
