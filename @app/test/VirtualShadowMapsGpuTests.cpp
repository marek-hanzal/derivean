// Cohesive automated real-GPU contract suite (776 lines) for Issue #727 (Clipmap Virtual Shadow Maps with Persistent
// Page Cache): verifies close-up VSM-only shadow contrast, Seed 42 terrain shadows, > 90% cache hit rate, sun-shift
// and spatial world-region invalidation, static-camera TSR skipped-pass cache integrity & monotonic readback
// harvesting, isolated cold-vs-warm GPU timing (< 0.5 ms), and bounded VRAM (<= 68 MiB).
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "virtual-shadow-maps/fn/ApplyVirtualShadowCounterWords.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double virtualShadowTestPlanetRadiusMeters = 6'371'000.0;

struct LuminanceDistribution {
    double minimumLuminance = 255.0;
    double maximumLuminance = 0.0;
    double meanLuminance = 0.0;
    double tenthPercentileLuminance = 0.0;
    double ninetiethPercentileLuminance = 0.0;
    bool allFinite = true;
};

[[nodiscard]] LuminanceDistribution measureRegionLuminanceDistribution(const SDL_Surface& surface, int startX,
                                                                       int startY, int width, int height) {
    LuminanceDistribution distribution{};
    const int endY = std::min(startY + height, surface.h);
    const int endX = std::min(startX + width, surface.w);
    std::vector<double> samples;
    samples.reserve(static_cast<std::size_t>(std::max(0, endX - startX)) *
                    static_cast<std::size_t>(std::max(0, endY - startY)));
    double sum = 0.0;
    for (int row = std::max(0, startY); row < endY; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = std::max(0, startX); column < endX; ++column) {
            const double red = static_cast<double>(pixels[column * 3 + 0]);
            const double green = static_cast<double>(pixels[column * 3 + 1]);
            const double blue = static_cast<double>(pixels[column * 3 + 2]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            if (!std::isfinite(luminance)) {
                distribution.allFinite = false;
                continue;
            }
            distribution.minimumLuminance = std::min(distribution.minimumLuminance, luminance);
            distribution.maximumLuminance = std::max(distribution.maximumLuminance, luminance);
            sum += luminance;
            samples.push_back(luminance);
        }
    }
    if (!samples.empty()) {
        distribution.meanLuminance = sum / static_cast<double>(samples.size());
        std::sort(samples.begin(), samples.end());
        distribution.tenthPercentileLuminance = samples[samples.size() / 10U];
        distribution.ninetiethPercentileLuminance = samples[(samples.size() * 9U) / 10U];
    }
    return distribution;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildSeed42ShadowRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, virtualShadowTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 727U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = virtualShadowTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = false;
    planetary->cellElevationsMeters.resize(cellCount, 280.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 282.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.34f, 0.30f, 0.26f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.28f);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.58f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 420.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 120.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 80.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.25f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 22.0f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double ridgeMeters = 320.0 + 780.0 * std::sin(direction.coordinateX * 6.5 + direction.coordinateZ * 4.0) +
                                   460.0 * std::cos(direction.coordinateY * 7.5);
        planetary->cellElevationsMeters[cellIndex] = ridgeMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(ridgeMeters);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(320.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 727U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    // Add multi-scale alpine ridge chains (near ~90 m, mid ~240 m, far ~420 m) on Seed 42 terrain so both close-up
    // and mid/far clipmap levels cast crisp directional mountain shadows across sunlit valleys.
    const auto ridgeAnchor = makeTestSurfaceExplorer(false, 2.0, 0.0, -0.20, {0.0, 0.0});
    const auto ridgeOverlay = buildSyntheticSurfaceRelief(
        ridgeAnchor, virtualShadowTestPlanetRadiusMeters, 4.0, 256U, revision,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double nearMassif =
                95.0 * std::exp(-((eastMeters - 110.0) * (eastMeters - 110.0)) / (2.0 * 28.0 * 28.0));
            const double midRidge =
                140.0 * std::exp(-((eastMeters - 280.0) * (eastMeters - 280.0)) / (2.0 * 44.0 * 44.0));
            const double southSpur =
                65.0 * std::exp(-((southMeters - 160.0) * (southMeters - 160.0)) / (2.0 * 36.0 * 36.0));
            const double undulation = 14.0 * std::sin(southMeters * 0.028) * std::cos(eastMeters * 0.021);
            elevationMetersOut = 320.0 + nearMassif + midRidge + southSpur + undulation;
            temperatureKelvinOut = 282.0f;
            matteAlbedoOut = {0.36f, 0.32f, 0.28f};
        });
    relief.localFlow = ridgeOverlay.localFlow;
    return relief;
}

[[nodiscard]] PresentedFrame::Surface renderVirtualShadowTestFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    bool allowProgressiveStreaming, std::uint32_t widthPixels = 640U, std::uint32_t heightPixels = 360U) {
    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
    options.clayGeometryMode = true;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       virtualShadowTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] bool verifyCloseUpVirtualShadowContrast(render::device::GraphicsDevice& graphicsDevice,
                                                      render::world::PlanetSurfaceRenderer& renderer,
                                                      const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    // Camera looks East across flat foreground ground toward a 14 m tall escarpment at East = +12..+20 m (< 24 m!).
    // Because SurfaceLightingClipmap horizon shadows begin at 24 m when VSM is active, ONLY VSM can shadow this patch!
    const auto explorer = makeTestSurfaceExplorer(true, 10.0, 0.5 * std::numbers::pi, -0.42, {-8.0, 0.0});
    const auto flatRelief = buildSyntheticSurfaceRelief(
        explorer, virtualShadowTestPlanetRadiusMeters, 1.0, 128U, 72701U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 275.0f;
            matteAlbedoOut = {0.42f, 0.40f, 0.38f};
        });
    const auto escarpmentRelief =
        buildSyntheticSurfaceRelief(explorer, virtualShadowTestPlanetRadiusMeters, 1.0, 128U, 72702U,
                                    [](double eastMeters, double, double& elevationMetersOut,
                                       float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                        elevationMetersOut = (eastMeters >= 11.0 && eastMeters <= 21.0) ? 14.0 : 0.0;
                                        temperatureKelvinOut = 275.0f;
                                        matteAlbedoOut = {0.42f, 0.40f, 0.38f};
                                    });

    const double lowSunRadians = 24.0 * std::numbers::pi / 180.0;
    const glm::dvec3 lowEastSun = explorer.east * std::cos(lowSunRadians) + explorer.up * std::sin(lowSunRadians);
    const double highSunRadians = 82.0 * std::numbers::pi / 180.0;
    const glm::dvec3 highEastSun = explorer.east * std::cos(highSunRadians) + explorer.up * std::sin(highSunRadians);
    const auto lowSunSky = makeDirectionalSunSkyLayout(lowEastSun);
    const auto highSunSky = makeDirectionalSunSkyLayout(highEastSun);

    const auto flatLowImage =
        renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, flatRelief, lowSunSky, false);
    const auto escarpmentLowImage = renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer,
                                                                 escarpmentRelief, lowSunSky, false);
    const auto flatHighImage =
        renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, flatRelief, highSunSky, false);
    const auto escarpmentHighImage = renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer,
                                                                  escarpmentRelief, highSunSky, false);
    if (!flatLowImage || !escarpmentLowImage || !flatHighImage || !escarpmentHighImage) {
        return false;
    }

    // Measure foreground ground patch directly westward of the escarpment (bottom-center of 640x360 frame).
    const auto flatLowPatch = measureSurfacePatchColor(*flatLowImage, 220, 235, 200, 90);
    const auto escarpmentLowPatch = measureSurfacePatchColor(*escarpmentLowImage, 220, 235, 200, 90);
    const auto flatHighPatch = measureSurfacePatchColor(*flatHighImage, 220, 235, 200, 90);
    const auto escarpmentHighPatch = measureSurfacePatchColor(*escarpmentHighImage, 220, 235, 200, 90);
    const auto fullFrameCheck = measureRegionLuminanceDistribution(*escarpmentLowImage, 0, 0, 640, 360);

    const bool flatGroundSunlitNoAcne = flatLowPatch.meanLuminance > 45.0;
    const bool sharpVirtualShadowCast = escarpmentLowPatch.meanLuminance < flatLowPatch.meanLuminance * 0.55;
    const bool overheadShadowCleared =
        flatHighPatch.meanLuminance > 80.0 && escarpmentHighPatch.meanLuminance > flatHighPatch.meanLuminance * 0.85;
    const bool passed =
        flatGroundSunlitNoAcne && sharpVirtualShadowCast && overheadShadowCleared && fullFrameCheck.allFinite;
    std::printf(
        "  [virtual-shadow-maps] close-up-vsm flatLow=%.2f ridgeLow=%.2f flatHigh=%.2f ridgeHigh=%.2f pass=%d\n",
        flatLowPatch.meanLuminance, escarpmentLowPatch.meanLuminance, flatHighPatch.meanLuminance,
        escarpmentHighPatch.meanLuminance, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifySeed42CacheHitInvalidationAndBudget(render::device::GraphicsDevice& graphicsDevice,
                                                             render::world::PlanetSurfaceRenderer& renderer,
                                                             const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    const auto seed42Relief = buildSeed42ShadowRelief(72703U);
    auto explorer = makeTestSurfaceExplorer(true, 450.0, 0.5 * std::numbers::pi, -0.34, {-40.0, 0.0});
    const double groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, virtualShadowTestPlanetRadiusMeters, &seed42Relief);
    explorer.altitudeMeters = groundElevationMeters + 120.0;
    const double sunElevationRadians = 22.0 * std::numbers::pi / 180.0;
    const auto makeSunAtAzimuth = [&](double azimuthRadians) {
        const glm::dvec3 direction =
            (explorer.east * std::cos(azimuthRadians) + explorer.south * std::sin(azimuthRadians)) *
                std::cos(sunElevationRadians) +
            explorer.up * std::sin(sunElevationRadians);
        return makeDirectionalSunSkyLayout(direction);
    };
    const auto initialSunSky = makeSunAtAzimuth(0.18);

    // 1. Cold frame warm-up on Seed 42 planetary terrain.
    const auto coldImage = renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief,
                                                        initialSunSky, false);
    if (!coldImage) {
        return false;
    }
    const auto coldTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();
    const auto seed42Distribution = measureRegionLuminanceDistribution(*coldImage, 40, 120, 560, 220);

    // 2. Steady + subtle yaw + 2.5 m camera translation frames: verify persistent page cache hit rate > 90%!
    std::uint64_t totalRequestedWarm = 0U;
    std::uint64_t totalCachedHitWarm = 0U;
    std::uint32_t steadyDirtyCount = 0U;
    double warmEncodeMillisecondsSum = 0.0;
    constexpr int warmFrameCount = 8;
    for (int frameIndex = 0; frameIndex < warmFrameCount; ++frameIndex) {
        if (frameIndex == 4) {
            explorer.chartMeters.x += 2.5;
            explorer.yawRadians += 0.04;
        }
        const auto warmImage = renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer,
                                                            seed42Relief, initialSunSky, true);
        if (!warmImage) {
            return false;
        }
        const auto warmTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();
        totalRequestedWarm += warmTelemetry.requestedPageCount;
        totalCachedHitWarm += warmTelemetry.cachedHitPageCount;
        if (frameIndex < 4) {
            steadyDirtyCount += warmTelemetry.renderedDirtyPageCount;
            warmEncodeMillisecondsSum += warmTelemetry.virtualShadowMapPassMilliseconds;
        }
    }
    const double aggregateWarmHitRate =
        totalRequestedWarm > 0U ? (static_cast<double>(totalCachedHitWarm) / static_cast<double>(totalRequestedWarm))
                                : 0.0;
    const double averageWarmPassMilliseconds = warmEncodeMillisecondsSum / 4.0;

    // 3. Sub-threshold sun rotation (0.0008 rad < 0.0025 rad) MUST NOT invalidate cache.
    const std::uint64_t fullInvalidationsBeforeSmallShift =
        renderer.virtualShadowMapRenderer().telemetry().fullInvalidationCount;
    const auto subThresholdSunSky = makeSunAtAzimuth(0.18 + 0.0008);
    if (!renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, subThresholdSunSky,
                                      true)) {
        return false;
    }
    const auto subThresholdTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();

    // 4. Spatial world-region invalidation: invalidate ONLY pages overlapping a 64 m sphere on the camera-visible
    //    front slope of the near massif (East = +90 m, leaving distant mountain pages hot in the persistent cache!).
    const std::uint64_t regionalInvalidationsBefore = subThresholdTelemetry.regionalInvalidationCount;
    const std::uint64_t fullInvalidationsBeforeRegion = subThresholdTelemetry.fullInvalidationCount;
    const glm::vec3 visibleMassifSlopeAnchorMeters{90.0f, 385.0f, 0.0f};
    renderer.invalidateVirtualShadowWorldRegion(visibleMassifSlopeAnchorMeters, 64.0f);
    if (!renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, subThresholdSunSky,
                                      true)) {
        return false;
    }
    const auto regionInvalidatedTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();

    // 5. Large sun angular shift (0.08 rad > 0.0025 rad) MUST trigger full invalidation and dirty re-render!
    const std::uint64_t fullInvalidationsBeforeSunShift = regionInvalidatedTelemetry.fullInvalidationCount;
    const auto shiftedSunSky = makeSunAtAzimuth(0.18 + 0.08);
    if (!renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, shiftedSunSky,
                                      false)) {
        return false;
    }
    const auto sunShiftedTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();

    // 6. Confirm post-shift warm frame returns to 0 dirty pages, measure true isolated GPU execution time
    //    (cold full-invalidation vs warm cached 0-dirty-page frames), and check VRAM budget (<= 68 MiB).
    if (!renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, shiftedSunSky,
                                      true)) {
        return false;
    }
    const auto postShiftWarmTelemetry = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();
    const std::size_t virtualShadowGpuBytes = renderer.virtualShadowMapRenderer().allocatedGpuBytes();

    const SurfaceExplorerView benchmarkView =
        readSurfaceExplorerView(explorer, virtualShadowTestPlanetRadiusMeters, &seed42Relief);
    const glm::dvec3 benchmarkViewUp = glm::normalize(glm::cross(benchmarkView.right, benchmarkView.look));
    const render::world::PlanetSurfaceDrawOptions benchmarkOptions{};
    const float benchmarkAspectRatio = 640.0f / 360.0f;
    const float benchmarkFieldOfViewRadians = 1.04719755f;
    const float benchmarkFarPlaneMeters =
        4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const render::world::PlanetSurfaceUniforms benchmarkSurfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        explorer, benchmarkView, benchmarkViewUp, virtualShadowTestPlanetRadiusMeters, benchmarkAspectRatio,
        benchmarkFieldOfViewRadians, shiftedSunSky, benchmarkOptions, 0.94f);
    const render::visibilityBuffer::VisibilityCameraFrameUniforms benchmarkCameraUniforms =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            benchmarkView, benchmarkViewUp, benchmarkFieldOfViewRadians, benchmarkAspectRatio,
            render::world::planetSurfaceCameraNearPlaneMeters, benchmarkFarPlaneMeters, 640U, 360U, std::nullopt);
    const render::world::SurfaceFrameIdentity benchmarkFrameIdentity =
        renderer.sparseSignedDistanceRenderer().activeFrameIdentity();

    const auto measureIsolatedShadowGpuMilliseconds = [&](int iterationCount, bool forceColdInvalidate) {
        SDL_GPUDevice* deviceHandle = graphicsDevice.deviceHandle();
        SDL_WaitForGPUIdle(deviceHandle);
        double totalMilliseconds = 0.0;
        for (int iteration = 0; iteration < iterationCount; ++iteration) {
            if (forceColdInvalidate) {
                renderer.virtualShadowMapRenderer().invalidateAllPages();
            }
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
            if (commandBuffer == nullptr) {
                return -1.0;
            }
            const auto started = std::chrono::steady_clock::now();
            const bool recorded = renderer.virtualShadowMapRenderer().prepareAndRecordPasses(
                commandBuffer, benchmarkCameraUniforms, benchmarkSurfaceUniforms, benchmarkFrameIdentity, &seed42Relief,
                renderer.visibilityBufferRenderer().visibilityDepthBuffer(), renderer.adaptiveTerrainRenderer(), false);
            if (!recorded) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                renderer.virtualShadowMapRenderer().finishSubmission(false);
                return -1.0;
            }
            SDL_GPUFence* completionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (completionFence == nullptr) {
                renderer.virtualShadowMapRenderer().finishSubmission(false);
                return -1.0;
            }
            SDL_WaitForGPUFences(deviceHandle, true, &completionFence, 1U);
            totalMilliseconds +=
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            SDL_ReleaseGPUFence(deviceHandle, completionFence);
            renderer.virtualShadowMapRenderer().finishSubmission(true);
        }
        return totalMilliseconds / static_cast<double>(iterationCount);
    };

    const double coldIsolatedGpuMilliseconds = measureIsolatedShadowGpuMilliseconds(5, true);
    // Warm up 1 steady frame after the cold pass and harvest telemetry so the persistent pool is verified settled.
    static_cast<void>(measureIsolatedShadowGpuMilliseconds(1, false));
    static_cast<void>(renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously());
    const double warmIsolatedGpuMilliseconds = measureIsolatedShadowGpuMilliseconds(20, false);
    const double gpuSavingsPercent = (coldIsolatedGpuMilliseconds > 1.0e-4 && warmIsolatedGpuMilliseconds >= 0.0)
                                         ? (100.0 * (1.0 - warmIsolatedGpuMilliseconds / coldIsolatedGpuMilliseconds))
                                         : 0.0;

    const bool coldWarmedUp = coldTelemetry.requestedPageCount > 0U && coldTelemetry.renderedDirtyPageCount > 0U &&
                              coldTelemetry.allocatedPhysicalPages > 0U;
    const bool seed42ContrastValid =
        seed42Distribution.allFinite &&
        (seed42Distribution.ninetiethPercentileLuminance - seed42Distribution.tenthPercentileLuminance) > 8.0;
    const bool warmCacheHitRateValid = aggregateWarmHitRate > 0.90 && steadyDirtyCount == 0U;
    const bool subThresholdPreserved =
        subThresholdTelemetry.fullInvalidationCount == fullInvalidationsBeforeSmallShift &&
        subThresholdTelemetry.renderedDirtyPageCount == 0U;
    const bool regionalInvalidationValid =
        regionInvalidatedTelemetry.regionalInvalidationCount == regionalInvalidationsBefore + 1U &&
        regionInvalidatedTelemetry.fullInvalidationCount == fullInvalidationsBeforeRegion &&
        regionInvalidatedTelemetry.renderedDirtyPageCount > 0U && regionInvalidatedTelemetry.cachedHitPageCount > 0U;
    const bool sunShiftInvalidationValid =
        sunShiftedTelemetry.fullInvalidationCount == fullInvalidationsBeforeSunShift + 1U &&
        sunShiftedTelemetry.renderedDirtyPageCount > 0U && postShiftWarmTelemetry.renderedDirtyPageCount == 0U &&
        postShiftWarmTelemetry.pageCacheHitRate > 0.95;
    const bool warmPerformanceAndMemoryValid =
        averageWarmPassMilliseconds < 0.5 && warmIsolatedGpuMilliseconds >= 0.0 && warmIsolatedGpuMilliseconds < 0.5 &&
        coldIsolatedGpuMilliseconds > warmIsolatedGpuMilliseconds &&
        virtualShadowGpuBytes <= (68ULL * 1024ULL * 1024ULL);

    const bool passed = coldWarmedUp && seed42ContrastValid && warmCacheHitRateValid && subThresholdPreserved &&
                        regionalInvalidationValid && sunShiftInvalidationValid && warmPerformanceAndMemoryValid;
    std::printf(
        "  [virtual-shadow-maps] seed42-cache coldReq=%u coldDirty=%u allocPhys=%u warmHitRate=%.2f%% "
        "steadyDirty=%u regionDirty=%u regionHit=%u sunShiftDirty=%u postShiftHit=%.2f%% "
        "warmEncodeMs=%.3f coldGpuMs=%.3f warmGpuMs=%.3f gpuSavings=%.1f%% vramMiB=%.2f contrast=%.2f pass=%d\n",
        coldTelemetry.requestedPageCount, coldTelemetry.renderedDirtyPageCount, coldTelemetry.allocatedPhysicalPages,
        aggregateWarmHitRate * 100.0, steadyDirtyCount, regionInvalidatedTelemetry.renderedDirtyPageCount,
        regionInvalidatedTelemetry.cachedHitPageCount, sunShiftedTelemetry.renderedDirtyPageCount,
        postShiftWarmTelemetry.pageCacheHitRate * 100.0, averageWarmPassMilliseconds, coldIsolatedGpuMilliseconds,
        warmIsolatedGpuMilliseconds, gpuSavingsPercent, static_cast<double>(virtualShadowGpuBytes) / (1024.0 * 1024.0),
        seed42Distribution.ninetiethPercentileLuminance - seed42Distribution.tenthPercentileLuminance, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifySkippedPassNoPoisoningAndMonotonicReadback(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace render::virtualShadowMaps;
    using namespace engine::surfaceExplorer;

    // 1. Unit contract: monotonic frame-index guard ignores uninitialized and stale out-of-order ring readback slots.
    VirtualShadowMapTelemetry unitTelemetry{};
    std::uint32_t lastHarvestedFrameIndex = 0U;
    std::uint32_t lastHarvestedDirtyOrDeferredCount = 1U;
    std::array<std::uint32_t, virtualShadowCounterWordCount> zeroFrameWords{};
    const bool rejectedZeroFrame = !applyVirtualShadowCounterWords(unitTelemetry, lastHarvestedFrameIndex,
                                                                   lastHarvestedDirtyOrDeferredCount, zeroFrameWords) &&
                                   lastHarvestedFrameIndex == 0U && lastHarvestedDirtyOrDeferredCount == 1U;

    std::array<std::uint32_t, virtualShadowCounterWordCount> newerFrameFiveWords{};
    newerFrameFiveWords[0U] = 12U;
    newerFrameFiveWords[1U] = 9U;
    newerFrameFiveWords[2U] = 0U;
    newerFrameFiveWords[3U] = 9U;
    newerFrameFiveWords[5U] = 3U;
    newerFrameFiveWords[6U] = 5U;
    const bool appliedFrameFive =
        applyVirtualShadowCounterWords(unitTelemetry, lastHarvestedFrameIndex, lastHarvestedDirtyOrDeferredCount,
                                       newerFrameFiveWords) &&
        lastHarvestedFrameIndex == 5U && lastHarvestedDirtyOrDeferredCount == 3U &&
        unitTelemetry.pendingBudgetDeferredPages == 3U;

    std::array<std::uint32_t, virtualShadowCounterWordCount> staleFrameFourWords{};
    staleFrameFourWords[0U] = 9U;
    staleFrameFourWords[1U] = 9U;
    staleFrameFourWords[2U] = 0U;
    staleFrameFourWords[3U] = 9U;
    staleFrameFourWords[5U] = 0U;
    staleFrameFourWords[6U] = 4U;
    const bool rejectedStaleFrameFour =
        !applyVirtualShadowCounterWords(unitTelemetry, lastHarvestedFrameIndex, lastHarvestedDirtyOrDeferredCount,
                                        staleFrameFourWords) &&
        lastHarvestedFrameIndex == 5U && lastHarvestedDirtyOrDeferredCount == 3U &&
        unitTelemetry.pendingBudgetDeferredPages == 3U;

    std::array<std::uint32_t, virtualShadowCounterWordCount> duplicateFrameFiveWords = newerFrameFiveWords;
    duplicateFrameFiveWords[5U] = 0U;
    const bool rejectedDuplicateFrameFive =
        !applyVirtualShadowCounterWords(unitTelemetry, lastHarvestedFrameIndex, lastHarvestedDirtyOrDeferredCount,
                                        duplicateFrameFiveWords) &&
        lastHarvestedDirtyOrDeferredCount == 3U;

    std::array<std::uint32_t, virtualShadowCounterWordCount> nextFrameSixWords{};
    nextFrameSixWords[0U] = 12U;
    nextFrameSixWords[1U] = 9U;
    nextFrameSixWords[2U] = 3U;
    nextFrameSixWords[3U] = 12U;
    nextFrameSixWords[5U] = 0U;
    nextFrameSixWords[6U] = 6U;
    const bool appliedFrameSix = applyVirtualShadowCounterWords(unitTelemetry, lastHarvestedFrameIndex,
                                                                lastHarvestedDirtyOrDeferredCount, nextFrameSixWords) &&
                                 lastHarvestedFrameIndex == 6U && lastHarvestedDirtyOrDeferredCount == 3U &&
                                 unitTelemetry.renderedDirtyPageCount == 3U &&
                                 unitTelemetry.pendingBudgetDeferredPages == 0U;
    const bool monotonicReadbackPassed = rejectedZeroFrame && appliedFrameFive && rejectedStaleFrameFour &&
                                         rejectedDuplicateFrameFive && appliedFrameSix;

    // 2. Real-GPU regression: static unjittered camera with skipped Pass 4/5 must zero Pass 3 budget so newly visible
    //    TSR-jittered / uncovered pages are NEVER stamped ValidDepth without rasterization, and instead increment
    //    pendingBudgetDeferredPages to wake Pass 4/5 automatically on the next frame.
    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;
    const auto seed42Relief = buildSeed42ShadowRelief(72704U);
    auto explorer = makeTestSurfaceExplorer(true, 450.0, 0.5 * std::numbers::pi, -0.34, {-40.0, 0.0});
    const double groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, virtualShadowTestPlanetRadiusMeters, &seed42Relief);
    explorer.altitudeMeters = groundElevationMeters + 120.0;
    const double sunElevationRadians = 22.0 * std::numbers::pi / 180.0;
    const glm::dvec3 sunDirection =
        (explorer.east * std::cos(0.18) + explorer.south * std::sin(0.18)) * std::cos(sunElevationRadians) +
        explorer.up * std::sin(sunElevationRadians);
    const auto sunSky = makeDirectionalSunSkyLayout(sunDirection);
    if (!renderVirtualShadowTestFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, false,
                                      widthPixels, heightPixels)) {
        return false;
    }

    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    const auto downloadUint32Buffer = [&](SDL_GPUBuffer* sourceBuffer, std::uint32_t wordCount,
                                          std::vector<std::uint32_t>& wordsOut) -> bool {
        const std::uint32_t byteSize = wordCount * sizeof(std::uint32_t);
        const SDL_GPUTransferBufferCreateInfo transferInformation{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = byteSize,
            .props = 0U,
        };
        SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
        if (transferBuffer == nullptr) {
            return false;
        }
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
        if (copyPass == nullptr) {
            if (commandBuffer != nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
            }
            SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
            return false;
        }
        const SDL_GPUBufferRegion sourceRegion{.buffer = sourceBuffer, .offset = 0U, .size = byteSize};
        const SDL_GPUTransferBufferLocation destinationLocation{.transfer_buffer = transferBuffer, .offset = 0U};
        SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
        SDL_EndGPUCopyPass(copyPass);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        const bool waited = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        }
        if (!waited) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
            return false;
        }
        const void* mapped = SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, false);
        if (mapped == nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
            return false;
        }
        wordsOut.resize(wordCount);
        std::memcpy(wordsOut.data(), mapped, byteSize);
        SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return true;
    };

    const auto createUint32ReadBuffer = [&](const std::vector<std::uint32_t>& words) -> SDL_GPUBuffer* {
        const auto byteSize = static_cast<std::uint32_t>(words.size() * sizeof(std::uint32_t));
        const SDL_GPUBufferCreateInfo bufferInformation{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = byteSize,
            .props = 0U,
        };
        SDL_GPUBuffer* buffer = SDL_CreateGPUBuffer(gpuDevice, &bufferInformation);
        const SDL_GPUTransferBufferCreateInfo transferInformation{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
            .size = byteSize,
            .props = 0U,
        };
        SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
        if (buffer == nullptr || transferBuffer == nullptr) {
            if (buffer != nullptr) {
                SDL_ReleaseGPUBuffer(gpuDevice, buffer);
            }
            if (transferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
            }
            return nullptr;
        }
        void* mapped = SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true);
        std::memcpy(mapped, words.data(), byteSize);
        SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        const SDL_GPUTransferBufferLocation sourceLocation{.transfer_buffer = transferBuffer, .offset = 0U};
        const SDL_GPUBufferRegion destinationRegion{.buffer = buffer, .offset = 0U, .size = byteSize};
        SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
        SDL_EndGPUCopyPass(copyPass);
        static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return buffer;
    };

    std::vector<std::uint32_t> fullDepthWords;
    if (!downloadUint32Buffer(renderer.visibilityBufferRenderer().visibilityDepthBuffer(), widthPixels * heightPixels,
                              fullDepthWords)) {
        return false;
    }
    std::vector<std::uint32_t> leftHalfDepthWords = fullDepthWords;
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        for (std::uint32_t columnIndex = widthPixels / 2U; columnIndex < widthPixels; ++columnIndex) {
            leftHalfDepthWords[static_cast<std::size_t>(rowIndex) * widthPixels + columnIndex] = 0U;
        }
    }
    SDL_GPUBuffer* leftHalfDepthBuffer = createUint32ReadBuffer(leftHalfDepthWords);
    SDL_GPUBuffer* fullDepthBuffer = createUint32ReadBuffer(fullDepthWords);
    if (leftHalfDepthBuffer == nullptr || fullDepthBuffer == nullptr) {
        if (leftHalfDepthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, leftHalfDepthBuffer);
        }
        if (fullDepthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, fullDepthBuffer);
        }
        return false;
    }

    const SurfaceExplorerView explorerView =
        readSurfaceExplorerView(explorer, virtualShadowTestPlanetRadiusMeters, &seed42Relief);
    const glm::dvec3 viewUp = glm::normalize(glm::cross(explorerView.right, explorerView.look));
    const render::world::PlanetSurfaceDrawOptions surfaceOptions{};
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    const float fieldOfViewRadians = 1.04719755f;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const render::world::PlanetSurfaceUniforms unjitteredSurfaceUniforms =
        render::world::buildPlanetSurfaceUniforms(explorer, explorerView, viewUp, virtualShadowTestPlanetRadiusMeters,
                                                  aspectRatio, fieldOfViewRadians, sunSky, surfaceOptions, 0.94f);
    const render::visibilityBuffer::VisibilityCameraFrameUniforms unjitteredCameraUniforms =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            explorerView, viewUp, fieldOfViewRadians, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, widthPixels, heightPixels, std::nullopt);
    const render::visibilityBuffer::VisibilityCameraFrameUniforms jitteredCameraUniforms =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            explorerView, viewUp, fieldOfViewRadians, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, widthPixels, heightPixels, std::nullopt, glm::vec2{0.0012f, -0.0017f});
    const render::world::SurfaceFrameIdentity frameIdentity =
        renderer.sparseSignedDistanceRenderer().activeFrameIdentity();

    const auto runSingleVirtualShadowStep = [&](const render::visibilityBuffer::VisibilityCameraFrameUniforms& camera,
                                                SDL_GPUBuffer* depthBuffer, bool allowProgressiveStreaming,
                                                VirtualShadowMapTelemetry& telemetryOut,
                                                std::uint32_t& recordedBudgetOut) -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        const bool recorded = renderer.virtualShadowMapRenderer().prepareAndRecordPasses(
            commandBuffer, camera, unjitteredSurfaceUniforms, frameIdentity, &seed42Relief, depthBuffer,
            renderer.adaptiveTerrainRenderer(), allowProgressiveStreaming);
        if (!recorded) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            renderer.virtualShadowMapRenderer().finishSubmission(false);
            return false;
        }
        recordedBudgetOut = renderer.virtualShadowMapRenderer().currentUniforms().frameAndBudgetParameters.y;
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            renderer.virtualShadowMapRenderer().finishSubmission(false);
            return false;
        }
        const bool waited = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, fence);
        renderer.virtualShadowMapRenderer().finishSubmission(waited);
        if (!waited) {
            return false;
        }
        telemetryOut = renderer.virtualShadowMapRenderer().readbackTelemetrySynchronously();
        return true;
    };

    renderer.virtualShadowMapRenderer().invalidateAllPages();
    VirtualShadowMapTelemetry frame1Telemetry{};
    VirtualShadowMapTelemetry frame2Telemetry{};
    VirtualShadowMapTelemetry frame3Telemetry{};
    VirtualShadowMapTelemetry frame4Telemetry{};
    VirtualShadowMapTelemetry frame5Telemetry{};
    VirtualShadowMapTelemetry frame6Telemetry{};
    std::uint32_t frame1Budget = 0U;
    std::uint32_t frame2Budget = 0U;
    std::uint32_t frame3Budget = 999U;
    std::uint32_t frame4Budget = 0U;
    std::uint32_t frame5Budget = 0U;
    std::uint32_t frame6Budget = 999U;

    std::vector<std::uint32_t> pageTableAfterFrame2;
    std::vector<std::uint32_t> pageTableAfterFrame3;
    std::vector<std::uint32_t> pageTableAfterFrame4;
    const bool stepsSucceeded =
        runSingleVirtualShadowStep(unjitteredCameraUniforms, leftHalfDepthBuffer, false, frame1Telemetry,
                                   frame1Budget) &&
        runSingleVirtualShadowStep(unjitteredCameraUniforms, leftHalfDepthBuffer, true, frame2Telemetry,
                                   frame2Budget) &&
        downloadUint32Buffer(renderer.virtualShadowMapRenderer().virtualPageTableBuffer(),
                             virtualShadowTotalVirtualPageCount, pageTableAfterFrame2) &&
        runSingleVirtualShadowStep(jitteredCameraUniforms, fullDepthBuffer, true, frame3Telemetry, frame3Budget) &&
        downloadUint32Buffer(renderer.virtualShadowMapRenderer().virtualPageTableBuffer(),
                             virtualShadowTotalVirtualPageCount, pageTableAfterFrame3) &&
        runSingleVirtualShadowStep(jitteredCameraUniforms, fullDepthBuffer, false, frame4Telemetry, frame4Budget) &&
        downloadUint32Buffer(renderer.virtualShadowMapRenderer().virtualPageTableBuffer(),
                             virtualShadowTotalVirtualPageCount, pageTableAfterFrame4) &&
        runSingleVirtualShadowStep(jitteredCameraUniforms, fullDepthBuffer, true, frame5Telemetry, frame5Budget) &&
        runSingleVirtualShadowStep(jitteredCameraUniforms, fullDepthBuffer, true, frame6Telemetry, frame6Budget);

    SDL_ReleaseGPUBuffer(gpuDevice, leftHalfDepthBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, fullDepthBuffer);
    if (!stepsSucceeded) {
        return false;
    }

    constexpr std::uint32_t flagAllocated = 1U << 10U;
    constexpr std::uint32_t flagValidDepth = 1U << 13U;
    std::uint32_t poisonedSlotsDuringSkippedPass = 0U;
    std::uint32_t newlyRasterizedValidSlotsAfterWake = 0U;
    for (std::uint32_t slotIndex = 0U; slotIndex < virtualShadowTotalVirtualPageCount; ++slotIndex) {
        const bool validAtFrame2 = (pageTableAfterFrame2[slotIndex] & flagValidDepth) != 0U;
        const bool allocatedOrValidAtFrame3 =
            (pageTableAfterFrame3[slotIndex] & (flagAllocated | flagValidDepth)) != 0U;
        const bool allocatedAndValidAtFrame4 =
            (pageTableAfterFrame4[slotIndex] & (flagAllocated | flagValidDepth)) == (flagAllocated | flagValidDepth);
        if (!validAtFrame2 && allocatedOrValidAtFrame3) {
            ++poisonedSlotsDuringSkippedPass;
        }
        if (!validAtFrame2 && allocatedAndValidAtFrame4) {
            ++newlyRasterizedValidSlotsAfterWake;
        }
    }

    const bool settledBeforeSkip = frame1Telemetry.renderedDirtyPageCount > 0U &&
                                   frame2Telemetry.renderedDirtyPageCount == 0U &&
                                   frame2Telemetry.pendingBudgetDeferredPages == 0U;
    const bool skippedPassSafe = frame3Budget == 0U && frame3Telemetry.renderedDirtyPageCount == 0U &&
                                 frame3Telemetry.pendingBudgetDeferredPages > 0U &&
                                 frame3Telemetry.allocatedPhysicalPages == frame2Telemetry.allocatedPhysicalPages &&
                                 frame3Telemetry.cachedHitPageCount > 0U && poisonedSlotsDuringSkippedPass == 0U;
    const bool wokeNextFrame = frame4Budget > 0U && frame4Telemetry.renderedDirtyPageCount > 0U &&
                               frame4Telemetry.pendingBudgetDeferredPages == 0U &&
                               frame4Telemetry.allocatedPhysicalPages > frame2Telemetry.allocatedPhysicalPages &&
                               newlyRasterizedValidSlotsAfterWake > 0U;
    const bool resettledCleanly = frame5Telemetry.renderedDirtyPageCount == 0U &&
                                  frame5Telemetry.pendingBudgetDeferredPages == 0U && frame6Budget == 0U &&
                                  frame6Telemetry.renderedDirtyPageCount == 0U &&
                                  frame6Telemetry.pendingBudgetDeferredPages == 0U;

    const bool passed =
        monotonicReadbackPassed && settledBeforeSkip && skippedPassSafe && wokeNextFrame && resettledCleanly;
    std::printf("  [virtual-shadow-maps] skipped-pass-integrity monotonic=%d f3Budget=%u f3Dirty=%u f3Deferred=%u "
                "poisoned=%u f4Budget=%u f4Dirty=%u wokeValid=%u f6Budget=%u pass=%d\n",
                monotonicReadbackPassed ? 1 : 0, frame3Budget, frame3Telemetry.renderedDirtyPageCount,
                frame3Telemetry.pendingBudgetDeferredPages, poisonedSlotsDuringSkippedPass, frame4Budget,
                frame4Telemetry.renderedDirtyPageCount, newlyRasterizedValidSlotsAfterWake, frame6Budget,
                passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyVirtualShadowMapsGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    const bool closeUpPassed = verifyCloseUpVirtualShadowContrast(graphicsDevice, renderer, skyTextures);
    const bool seed42Passed = verifySeed42CacheHitInvalidationAndBudget(graphicsDevice, renderer, skyTextures);
    const bool skippedPassIntegrityPassed =
        verifySkippedPassNoPoisoningAndMonotonicReadback(graphicsDevice, renderer, skyTextures);
    renderer.release();
    skyTextures.release();
    return closeUpPassed && seed42Passed && skippedPassIntegrityPassed;
}

} // namespace derivean::application::test
