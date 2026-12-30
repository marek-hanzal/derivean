// Cohesive GPU test helper header (508 lines): frame capture, isolated 2-pass timing & VRAM benchmark, planetary
// plain fixture, submerged translucent-water temporal convergence helper, and A/B PNG export for Issue #621.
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
#include <cstring>
#include <filesystem>
#include <glm/geometric.hpp>
#include <glm/gtc/packing.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>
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
            // Populate exact stationary depth row (row 3 = {view.look, 0}) so isolated temporal timing executes the
            // full 2x2 opaque-guide disocclusion, history fetch, and neighborhood-clamping path on every pixel.
            temporalFrame.previousUnjitteredViewProjectionInCurrentChart[0][3] = static_cast<float>(view.look.x);
            temporalFrame.previousUnjitteredViewProjectionInCurrentChart[1][3] = static_cast<float>(view.look.y);
            temporalFrame.previousUnjitteredViewProjectionInCurrentChart[2][3] = static_cast<float>(view.look.z);
            temporalFrame.previousUnjitteredViewProjectionInCurrentChart[3][3] = 0.0f;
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
    for (int pass = 0; pass < 5; ++pass) {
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

struct SubmergedWaterTemporalResult {
    bool passed = false;
    bool hasTranslucentWater = false;
    bool globalIlluminationActive = false;
    double rawGlobalIlluminationDelta = 0.0;
    double resolvedGlobalIlluminationDelta = 0.0;
    double lateImageLuminanceDelta = 0.0;
};

[[nodiscard]] inline bool downloadHalfResolutionGlobalIlluminationPatch(render::device::GraphicsDevice& graphicsDevice,
                                                                        SDL_GPUTexture* texture, std::uint32_t originX,
                                                                        std::uint32_t originY, std::uint32_t width,
                                                                        std::uint32_t height,
                                                                        std::vector<glm::vec4>& texelsOut) {
    SDL_GPUDevice* const device = graphicsDevice.deviceHandle();
    if (device == nullptr || texture == nullptr || width == 0U || height == 0U) {
        return false;
    }
    const std::size_t texelCount = static_cast<std::size_t>(width) * static_cast<std::size_t>(height);
    const std::uint32_t transferByteCount = static_cast<std::uint32_t>(texelCount * 8U);
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, transferByteCount,
                                                              0U};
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
    const SDL_GPUTextureRegion sourceRegion{texture, 0U, 0U, originX, originY, 0U, width, height, 1U};
    const SDL_GPUTextureTransferInfo destinationInfo{transferBuffer, 0U, width, height};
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
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    texelsOut.resize(texelCount);
    const auto* rawHalfWords = static_cast<const std::uint16_t*>(mapped);
    for (std::size_t index = 0U; index < texelCount; ++index) {
        texelsOut[index] = {
            glm::unpackHalf1x16(rawHalfWords[index * 4U + 0U]),
            glm::unpackHalf1x16(rawHalfWords[index * 4U + 1U]),
            glm::unpackHalf1x16(rawHalfWords[index * 4U + 2U]),
            glm::unpackHalf1x16(rawHalfWords[index * 4U + 3U]),
        };
    }
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

[[nodiscard]] inline double measureMeanAbsoluteGlobalIlluminationPatchDelta(const std::vector<glm::vec4>& first,
                                                                            const std::vector<glm::vec4>& second) {
    if (first.empty() || first.size() != second.size()) {
        return 1.0e6;
    }
    double sum = 0.0;
    for (std::size_t index = 0U; index < first.size(); ++index) {
        const glm::vec4 delta = glm::abs(first[index] - second[index]);
        sum += static_cast<double>(delta.x + delta.y + delta.z + delta.w) * 0.25;
    }
    return sum / static_cast<double>(first.size());
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildFlatPlanetaryPlainRelief(double planetRadiusMeters) {
    using namespace engine::surfaceExplorer;
    const auto sphereGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = sphereGrid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = sphereGrid;
    planetary->planetSeed = 621U;
    planetary->referenceRadiusMeters = planetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 120'000.0;
    planetary->sourceRunIdentity = 621U;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->cellElevationsMeters.assign(cellCount, 100.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(100.0));
    planetary->cellSlopeMagnitudes.assign(cellCount, 0.0f);
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 285.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.42f, 0.42f, 0.42f});
    planetary->cellPlasticDamages.assign(cellCount, 0.0f);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, 0U);
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 1.0f);
    planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(100.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 621U;
    relief.sourceMatterRevision = 1U;
    relief.baseRevision = 621U;
    relief.revision = 621U;
    return relief;
}

[[nodiscard]] inline SubmergedWaterTemporalResult verifySubmergedTranslucentWaterTemporalStability(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    SubmergedWaterTemporalResult result{};
    surfaceRenderer.setSurfaceLandingGeneration(6217U);
    engine::surfaceExplorer::SurfaceExplorer explorer = temporalTest::makeTemporalTestExplorer();
    const ShowcaseArchetypeFixture fixture = buildShowcaseReliefForArchetype("cascades", explorer);
    if (fixture.poses.empty()) {
        return result;
    }
    const ShowcaseCameraPose& pose = fixture.poses[0U];
    explorer.chartMeters = pose.chartMeters;
    explorer.altitudeMeters = pose.altitudeMeters;
    explorer.yawRadians = pose.yawRadians;
    explorer.pitchRadians = pose.pitchRadians;
    const glm::dvec3 sunDirectionWorld =
        glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                       explorer.south * pose.sunDirectionLocal.z);
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    // Warm up 4 static frames so Sparse SDF brick quarantine clears and Band A bricks are 100% resident before TAA.
    render::world::PlanetSurfaceDrawOptions warmupOptions = baseOptions;
    warmupOptions.sdfGlobalIlluminationEnabled = true;
    warmupOptions.temporalAntialiasingEnabled = false;
    warmupOptions.depthTargetWidthPixels = widthPixels;
    warmupOptions.depthTargetHeightPixels = heightPixels;
    for (int warmupIndex = 0; warmupIndex < 4; ++warmupIndex) {
        auto warmupFrame = renderSdfGlobalIlluminationFrame(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget, explorer, fixture.planetRadiusMeters,
            aspectRatio, skyLayout, fixture.relief, warmupOptions, widthPixels, heightPixels);
        if (!warmupFrame) {
            return result;
        }
    }

    render::world::PlanetSurfaceDrawOptions temporalOptions = warmupOptions;
    temporalOptions.temporalAntialiasingEnabled = true;

    const std::uint32_t patchOriginX = (widthPixels / 2U) / 5U;
    const std::uint32_t patchOriginY = ((heightPixels / 2U) * 45U) / 100U;
    const std::uint32_t patchWidth = ((widthPixels / 2U) * 3U) / 5U;
    const std::uint32_t patchHeight = ((heightPixels / 2U) * 45U) / 100U;

    std::vector<glm::vec4> rawFrame8;
    std::vector<glm::vec4> rawFrame9;
    std::vector<glm::vec4> patchFrame8;
    std::vector<glm::vec4> patchFrame9;
    PresentedFrame::Surface imageFrame8{nullptr, SDL_DestroySurface};
    PresentedFrame::Surface imageFrame9{nullptr, SDL_DestroySurface};

    for (int frameIndex = 0; frameIndex < 10; ++frameIndex) {
        auto frame = renderSdfGlobalIlluminationFrame(graphicsDevice, surfaceRenderer, skyTextures, depthTarget,
                                                      explorer, fixture.planetRadiusMeters, aspectRatio, skyLayout,
                                                      fixture.relief, temporalOptions, widthPixels, heightPixels);
        if (!frame || !verifyAllPixelsFinite(*frame)) {
            return result;
        }
        if (frameIndex == 8) {
            imageFrame8 = std::move(frame);
            if (!downloadHalfResolutionGlobalIlluminationPatch(
                    graphicsDevice, surfaceRenderer.sdfGlobalIlluminationRenderer().rawTexture(), patchOriginX,
                    patchOriginY, patchWidth, patchHeight, rawFrame8) ||
                !downloadHalfResolutionGlobalIlluminationPatch(
                    graphicsDevice, surfaceRenderer.sdfGlobalIlluminationRenderer().resolvedTexture(), patchOriginX,
                    patchOriginY, patchWidth, patchHeight, patchFrame8)) {
                return result;
            }
        } else if (frameIndex == 9) {
            imageFrame9 = std::move(frame);
            result.hasTranslucentWater = surfaceRenderer.gpuFluidRenderer().hasDrawableTranslucentFluid();
            result.globalIlluminationActive = surfaceRenderer.sdfGlobalIlluminationRenderer().isActiveThisFrame();
            if (!downloadHalfResolutionGlobalIlluminationPatch(
                    graphicsDevice, surfaceRenderer.sdfGlobalIlluminationRenderer().rawTexture(), patchOriginX,
                    patchOriginY, patchWidth, patchHeight, rawFrame9) ||
                !downloadHalfResolutionGlobalIlluminationPatch(
                    graphicsDevice, surfaceRenderer.sdfGlobalIlluminationRenderer().resolvedTexture(), patchOriginX,
                    patchOriginY, patchWidth, patchHeight, patchFrame9)) {
                return result;
            }
        }
    }

    result.rawGlobalIlluminationDelta = measureMeanAbsoluteGlobalIlluminationPatchDelta(rawFrame8, rawFrame9);
    result.resolvedGlobalIlluminationDelta = measureMeanAbsoluteGlobalIlluminationPatchDelta(patchFrame8, patchFrame9);
    result.lateImageLuminanceDelta = temporalTest::measureMeanAbsoluteLuminanceDifference(*imageFrame8, *imageFrame9);
    result.passed = result.hasTranslucentWater && result.globalIlluminationActive &&
                    result.rawGlobalIlluminationDelta > 1.0e-3 && result.resolvedGlobalIlluminationDelta < 0.004 &&
                    result.resolvedGlobalIlluminationDelta < result.rawGlobalIlluminationDelta * 0.25 &&
                    result.lateImageLuminanceDelta < 0.65;
    return result;
}

} // namespace derivean::application::test::sdfGlobalIlluminationTest
