// Cohesive automated real-GPU contract suite (443 lines) for Issue #727 (Clipmap Virtual Shadow Maps with Persistent
// Page Cache): verifies close-up VSM-only shadow contrast, Seed 42 terrain shadows, > 90% cache hit rate, sun-shift
// and spatial world-region invalidation, isolated cold-vs-warm GPU timing (< 0.5 ms), and bounded VRAM (<= 68 MiB).
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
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
    renderer.release();
    skyTextures.release();
    return closeUpPassed && seed42Passed;
}

} // namespace derivean::application::test
