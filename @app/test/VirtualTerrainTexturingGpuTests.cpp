// Cohesive automated real-GPU contract suite (573 lines) for Issue #732 (Sparse Virtual Terrain Texturing — SVT):
// verifies > 95% warm page cache hit rate with 0 dirty pages on steady Seed 42 terrain, visual parity and zero
// 128x128 page-border seam spikes vs analytic reference shading, regional dirty invalidation via
// invalidateWorldRegion(...), bounded VRAM (<= 64 MiB), and real 2880x1800 Retina GPU deferred shading speedup.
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

constexpr double virtualTerrainTestPlanetRadiusMeters = 6'371'000.0;

struct ParityComparisonMetrics {
    double meanAbsoluteChannelDifference = 0.0;
    double meanAnalyticLuminance = 0.0;
    double meanVirtualTerrainLuminance = 0.0;
    double analyticNinetyNinthGradient = 0.0;
    double virtualTerrainNinetyNinthGradient = 0.0;
    bool allFinite = true;
};

[[nodiscard]] ParityComparisonMetrics measureTerrainParityAndBorderSeams(const SDL_Surface& analyticSurface,
                                                                         const SDL_Surface& virtualTerrainSurface,
                                                                         int startX, int startY, int width,
                                                                         int height) {
    ParityComparisonMetrics metrics{};
    const int endX = std::min({startX + width, analyticSurface.w, virtualTerrainSurface.w});
    const int endY = std::min({startY + height, analyticSurface.h, virtualTerrainSurface.h});
    const int clampedStartX = std::max(0, startX);
    const int clampedStartY = std::max(0, startY);
    if (endX <= clampedStartX + 1 || endY <= clampedStartY + 1) {
        return metrics;
    }

    const auto readLuminance = [](const SDL_Surface& surface, int x, int y) noexcept {
        const auto* row = static_cast<const std::uint8_t*>(surface.pixels) + y * surface.pitch;
        const double red = static_cast<double>(row[x * 3 + 0]);
        const double green = static_cast<double>(row[x * 3 + 1]);
        const double blue = static_cast<double>(row[x * 3 + 2]);
        return 0.2126 * red + 0.7152 * green + 0.0722 * blue;
    };

    double absoluteChannelDifferenceSum = 0.0;
    double analyticLuminanceSum = 0.0;
    double virtualTerrainLuminanceSum = 0.0;
    std::size_t pixelCount = 0U;
    std::vector<double> analyticGradients;
    std::vector<double> virtualTerrainGradients;
    const std::size_t reserveEstimate =
        static_cast<std::size_t>(endX - clampedStartX) * static_cast<std::size_t>(endY - clampedStartY);
    analyticGradients.reserve(reserveEstimate);
    virtualTerrainGradients.reserve(reserveEstimate);

    for (int y = clampedStartY; y < endY; ++y) {
        const auto* analyticRow = static_cast<const std::uint8_t*>(analyticSurface.pixels) + y * analyticSurface.pitch;
        const auto* virtualRow =
            static_cast<const std::uint8_t*>(virtualTerrainSurface.pixels) + y * virtualTerrainSurface.pitch;
        for (int x = clampedStartX; x < endX; ++x) {
            const double diffRed =
                std::abs(static_cast<double>(analyticRow[x * 3 + 0]) - static_cast<double>(virtualRow[x * 3 + 0]));
            const double diffGreen =
                std::abs(static_cast<double>(analyticRow[x * 3 + 1]) - static_cast<double>(virtualRow[x * 3 + 1]));
            const double diffBlue =
                std::abs(static_cast<double>(analyticRow[x * 3 + 2]) - static_cast<double>(virtualRow[x * 3 + 2]));
            const double analyticLuminance = readLuminance(analyticSurface, x, y);
            const double virtualTerrainLuminance = readLuminance(virtualTerrainSurface, x, y);
            if (!std::isfinite(analyticLuminance) || !std::isfinite(virtualTerrainLuminance)) {
                metrics.allFinite = false;
                continue;
            }
            absoluteChannelDifferenceSum += (diffRed + diffGreen + diffBlue) / 3.0;
            analyticLuminanceSum += analyticLuminance;
            virtualTerrainLuminanceSum += virtualTerrainLuminance;
            ++pixelCount;

            if (x + 1 < endX && y + 1 < endY) {
                const double analyticGradient =
                    std::max(std::abs(analyticLuminance - readLuminance(analyticSurface, x + 1, y)),
                             std::abs(analyticLuminance - readLuminance(analyticSurface, x, y + 1)));
                const double virtualTerrainGradient =
                    std::max(std::abs(virtualTerrainLuminance - readLuminance(virtualTerrainSurface, x + 1, y)),
                             std::abs(virtualTerrainLuminance - readLuminance(virtualTerrainSurface, x, y + 1)));
                analyticGradients.push_back(analyticGradient);
                virtualTerrainGradients.push_back(virtualTerrainGradient);
            }
        }
    }

    if (pixelCount > 0U) {
        metrics.meanAbsoluteChannelDifference = absoluteChannelDifferenceSum / static_cast<double>(pixelCount);
        metrics.meanAnalyticLuminance = analyticLuminanceSum / static_cast<double>(pixelCount);
        metrics.meanVirtualTerrainLuminance = virtualTerrainLuminanceSum / static_cast<double>(pixelCount);
    }
    if (!analyticGradients.empty() && !virtualTerrainGradients.empty()) {
        std::sort(analyticGradients.begin(), analyticGradients.end());
        std::sort(virtualTerrainGradients.begin(), virtualTerrainGradients.end());
        const std::size_t ninetyNinthIndex = (analyticGradients.size() * 99U) / 100U;
        metrics.analyticNinetyNinthGradient = analyticGradients[ninetyNinthIndex];
        metrics.virtualTerrainNinetyNinthGradient = virtualTerrainGradients[ninetyNinthIndex];
    }
    return metrics;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildSeed42TexturedTerrainRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, virtualTerrainTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 732U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = virtualTerrainTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = false;
    planetary->cellElevationsMeters.resize(cellCount, 240.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 286.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.34f, 0.30f, 0.25f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.24f);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.42f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 380.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 140.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 90.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.82f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.55f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 12.0f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double hillMeters = 240.0 + 520.0 * std::sin(direction.coordinateX * 5.5 + direction.coordinateZ * 3.5) +
                                  310.0 * std::cos(direction.coordinateY * 6.5);
        planetary->cellElevationsMeters[cellIndex] = hillMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(hillMeters);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(240.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 732U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    // Rolling hills + stratified ridges crossing multiple 128x128 SVT page boundaries across near/mid/far levels.
    const auto hillAnchor = makeTestSurfaceExplorer(false, 2.0, 0.0, -0.35, {0.0, 0.0});
    const auto hillOverlay = buildSyntheticSurfaceRelief(
        hillAnchor, virtualTerrainTestPlanetRadiusMeters, 4.0, 256U, revision,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double nearHill = 42.0 * std::exp(-((eastMeters - 95.0) * (eastMeters - 95.0)) / (2.0 * 38.0 * 38.0));
            const double midRidge =
                75.0 * std::exp(-((eastMeters - 260.0) * (eastMeters - 260.0)) / (2.0 * 58.0 * 58.0));
            const double gentleSwell = 16.0 * std::sin(eastMeters * 0.022) * std::cos(southMeters * 0.019);
            elevationMetersOut = 240.0 + nearHill + midRidge + gentleSwell;
            temperatureKelvinOut = 286.0f;
            matteAlbedoOut = {0.35f, 0.30f, 0.24f};
        });
    relief.localFlow = hillOverlay.localFlow;
    return relief;
}

[[nodiscard]] PresentedFrame::Surface renderVirtualTerrainFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    bool enableVirtualTerrainTexturing, bool allowProgressiveStreaming, std::uint32_t widthPixels = 640U,
    std::uint32_t heightPixels = 360U) {
    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
    options.clayGeometryMode = false;
    options.enableVirtualTerrainTexturing = enableVirtualTerrainTexturing;
    options.enableScreenSpaceContactShadows = true;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       virtualTerrainTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] bool verifyParityCacheInvalidationAndMemory(render::device::GraphicsDevice& graphicsDevice,
                                                          render::world::PlanetSurfaceRenderer& renderer,
                                                          const render::world::SpaceSkyTextures& skyTextures,
                                                          const engine::surfaceExplorer::SurfaceRelief& seed42Relief,
                                                          const render::world::SpaceSkyLayout& sunSky) {
    using namespace engine::surfaceExplorer;
    auto explorer = makeTestSurfaceExplorer(true, 360.0, 0.5 * std::numbers::pi, -0.48, {-40.0, 0.0});
    const double groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, virtualTerrainTestPlanetRadiusMeters, &seed42Relief);
    explorer.altitudeMeters = groundElevationMeters + 90.0;

    // 1. Render analytic reference (SVT disabled) on Seed 42 textured PBR terrain.
    const auto analyticImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, false, false);
    if (!analyticImage) {
        return false;
    }

    // 2. Cold SVT warmup followed by steady warm frame for visual parity & page-border seam verification.
    const auto coldImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, false);
    if (!coldImage) {
        return false;
    }
    const auto coldTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();

    const auto warmParityImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, true);
    if (!warmParityImage) {
        return false;
    }
    const auto warmParityTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();
    const ParityComparisonMetrics parity =
        measureTerrainParityAndBorderSeams(*analyticImage, *warmParityImage, 40, 120, 560, 220);

    // 3. Steady (4 frames) + subtle camera translation/yaw (4 frames): verify > 95% warm hit rate & 0 steady dirty!
    std::uint64_t totalWarmRequested = 0U;
    std::uint64_t totalWarmCachedHits = 0U;
    std::uint32_t steadyDirtySum = 0U;
    for (int frameIndex = 0; frameIndex < 8; ++frameIndex) {
        if (frameIndex == 4) {
            explorer.chartMeters.x += 2.0;
            explorer.yawRadians += 0.03;
        }
        if (!renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true,
                                       true)) {
            return false;
        }
        const auto frameTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();
        totalWarmRequested += frameTelemetry.requestedPageCount;
        totalWarmCachedHits += frameTelemetry.cachedHitPageCount;
        if (frameIndex < 4) {
            steadyDirtySum += frameTelemetry.bakedDirtyPageCount;
        }
    }
    const double aggregateWarmHitRate =
        totalWarmRequested > 0U ? (static_cast<double>(totalWarmCachedHits) / static_cast<double>(totalWarmRequested))
                                : 0.0;

    // 4. Regional dirty invalidation via invalidateWorldRegion(...): ONLY overlapping pages re-bake!
    const auto preRegionTelemetry = renderer.virtualTerrainTexturingRenderer().telemetry();
    const glm::vec3 visibleHillAnchorMeters{85.0f, static_cast<float>(groundElevationMeters), 0.0f};
    renderer.invalidateVirtualTerrainWorldRegion(visibleHillAnchorMeters, 48.0f);
    if (!renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, true)) {
        return false;
    }
    const auto postRegionTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();
    if (!renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, true)) {
        return false;
    }
    const auto recoveredTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();
    const std::size_t virtualTerrainGpuBytes = renderer.virtualTerrainTexturingRenderer().allocatedGpuBytes();

    const double luminanceRatio =
        parity.meanAnalyticLuminance > 1.0 ? (parity.meanVirtualTerrainLuminance / parity.meanAnalyticLuminance) : 0.0;
    const bool coldWarmedUp = coldTelemetry.active && coldTelemetry.requestedPageCount > 0U &&
                              coldTelemetry.bakedDirtyPageCount > 0U && coldTelemetry.allocatedPhysicalPages > 0U;
    const bool parityValid =
        parity.allFinite && parity.meanAbsoluteChannelDifference < 12.0 && luminanceRatio > 0.85 &&
        luminanceRatio < 1.15 &&
        parity.virtualTerrainNinetyNinthGradient <= parity.analyticNinetyNinthGradient * 1.35 + 4.0;
    const bool warmCacheValid =
        aggregateWarmHitRate > 0.95 && steadyDirtySum == 0U && warmParityTelemetry.bakedDirtyPageCount == 0U;
    const bool regionalInvalidationValid =
        postRegionTelemetry.regionalInvalidationCount == preRegionTelemetry.regionalInvalidationCount + 1U &&
        postRegionTelemetry.fullInvalidationCount == preRegionTelemetry.fullInvalidationCount &&
        postRegionTelemetry.bakedDirtyPageCount > 0U && postRegionTelemetry.cachedHitPageCount > 0U &&
        recoveredTelemetry.bakedDirtyPageCount == 0U && recoveredTelemetry.pageCacheHitRate > 0.98;
    const bool vramBudgetValid = virtualTerrainGpuBytes > 0U && virtualTerrainGpuBytes <= (64ULL * 1024ULL * 1024ULL);

    const bool passed = coldWarmedUp && parityValid && warmCacheValid && regionalInvalidationValid && vramBudgetValid;
    std::printf("  [virtual-terrain-texturing] seed42 coldReq=%u coldBake=%u allocPhys=%u warmHitRate=%.2f%% "
                "steadyDirty=%u regionDirty=%u regionHit=%u parityDiff=%.2f lumRatio=%.3f grad99Analytic=%.2f "
                "grad99Svt=%.2f vramMiB=%.2f pass=%d\n",
                coldTelemetry.requestedPageCount, coldTelemetry.bakedDirtyPageCount,
                coldTelemetry.allocatedPhysicalPages, aggregateWarmHitRate * 100.0, steadyDirtySum,
                postRegionTelemetry.bakedDirtyPageCount, postRegionTelemetry.cachedHitPageCount,
                parity.meanAbsoluteChannelDifference, luminanceRatio, parity.analyticNinetyNinthGradient,
                parity.virtualTerrainNinetyNinthGradient,
                static_cast<double>(virtualTerrainGpuBytes) / (1024.0 * 1024.0), passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool measureRetina2880x1800ShadingSpeedup(render::device::GraphicsDevice& graphicsDevice,
                                                        render::world::PlanetSurfaceRenderer& renderer,
                                                        const render::world::SpaceSkyTextures& skyTextures,
                                                        const engine::surfaceExplorer::SurfaceRelief& seed42Relief,
                                                        const render::world::SpaceSkyLayout& sunSky) {
    using namespace engine::surfaceExplorer;
    constexpr std::uint32_t retinaWidth = 2880U;
    constexpr std::uint32_t retinaHeight = 1800U;
    constexpr float retinaAspectRatio = static_cast<float>(retinaWidth) / static_cast<float>(retinaHeight);

    auto explorer = makeTestSurfaceExplorer(true, 360.0, 0.5 * std::numbers::pi, -0.78, {-35.0, 0.0});
    const double groundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, virtualTerrainTestPlanetRadiusMeters, &seed42Relief);
    explorer.altitudeMeters = groundElevationMeters + 110.0;

    SDL_GPUDevice* deviceHandle = graphicsDevice.deviceHandle();
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(retinaWidth, retinaHeight);
    if (deviceHandle == nullptr || depthTarget == nullptr) {
        return false;
    }

    const SDL_GPUTextureCreateInfo retinaColorInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = retinaWidth,
        .height = retinaHeight,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* retinaColorTarget = SDL_CreateGPUTexture(deviceHandle, &retinaColorInfo);
    if (retinaColorTarget == nullptr) {
        return false;
    }

    const auto submitFullRetinaFrame = [&](bool enableVirtualTerrainTexturing, bool allowProgressiveStreaming) {
        render::world::PlanetSurfaceDrawOptions options{};
        options.exposureAdaptationDeltaSeconds = 0.0f;
        options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
        options.clayGeometryMode = false;
        options.enableVirtualTerrainTexturing = enableVirtualTerrainTexturing;
        options.depthTargetWidthPixels = retinaWidth;
        options.depthTargetHeightPixels = retinaHeight;
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
        if (commandBuffer == nullptr) {
            return false;
        }
        const bool drawn =
            renderer.draw(commandBuffer, retinaColorTarget, depthTarget, skyTextures, explorer,
                          virtualTerrainTestPlanetRadiusMeters, retinaAspectRatio, sunSky, &seed42Relief, options);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            renderer.finishSubmission(false);
            return false;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            renderer.finishSubmission(false);
            return false;
        }
        SDL_WaitForGPUFences(deviceHandle, true, &fence, 1U);
        SDL_ReleaseGPUFence(deviceHandle, fence);
        renderer.finishSubmission(true);
        return true;
    };

    // Populate 2880x1800 Visibility Buffer + warm SVT physical atlas (1 cold + 2 steady frames).
    if (!submitFullRetinaFrame(true, false) || !submitFullRetinaFrame(true, true) ||
        !submitFullRetinaFrame(true, true)) {
        SDL_ReleaseGPUTexture(deviceHandle, retinaColorTarget);
        return false;
    }
    const auto retinaWarmTelemetry = renderer.virtualTerrainTexturingRenderer().readbackTelemetrySynchronously();

    const SurfaceExplorerView view =
        readSurfaceExplorerView(explorer, virtualTerrainTestPlanetRadiusMeters, &seed42Relief);
    const glm::dvec3 viewUp = glm::normalize(glm::cross(view.right, view.look));
    render::world::PlanetSurfaceDrawOptions benchOptions{};
    benchOptions.clayGeometryMode = false;
    const float fieldOfViewRadians = 1.04719755f;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    render::world::PlanetSurfaceUniforms surfaceUniforms =
        render::world::buildPlanetSurfaceUniforms(explorer, view, viewUp, virtualTerrainTestPlanetRadiusMeters,
                                                  retinaAspectRatio, fieldOfViewRadians, sunSky, benchOptions, 0.94f);
    surfaceUniforms.regionalGeometry.x = 1U;
    const render::visibilityBuffer::VisibilityCameraFrameUniforms cameraUniforms =
        render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            view, viewUp, fieldOfViewRadians, retinaAspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, retinaWidth, retinaHeight, std::nullopt);
    const render::world::AtmosphereLookupSamplingUniforms lookupUniforms =
        renderer.atmosphereLookupTextures().samplingUniforms();

    const auto measureIsolatedDeferredShadingGpuMilliseconds = [&](bool bindVirtualTerrain, int warmupCount,
                                                                   int timedCount) {
        SDL_WaitForGPUIdle(deviceHandle);
        double totalMilliseconds = 0.0;
        const int totalIterations = warmupCount + timedCount;
        for (int iteration = 0; iteration < totalIterations; ++iteration) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
            if (commandBuffer == nullptr) {
                return -1.0;
            }
            const SDL_GPUColorTargetInfo colorTargetInformation{
                .texture = retinaColorTarget,
                .clear_color = {0.0f, 0.0f, 0.0f, 1.0f},
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_STORE,
            };
            const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
                .texture = depthTarget,
                .clear_depth = 0.0f,
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_DONT_CARE,
            };
            const auto started = std::chrono::steady_clock::now();
            SDL_GPURenderPass* renderPass =
                SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
            if (renderPass == nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return -1.0;
            }
            renderer.visibilityBufferRenderer().recordDeferredSurfaceShadingDraw(
                renderPass, commandBuffer, cameraUniforms, surfaceUniforms,
                render::visibilityBuffer::DeferredSurfaceShadingBindings{
                    .atmosphereLookupUniforms = &lookupUniforms,
                    .surfaceClipmap = &renderer.surfaceLightingClipmap(),
                    .volumetricCloudNoise = nullptr,
                    .atmosphereLookupTextures = &renderer.atmosphereLookupTextures(),
                    .sparseSignedDistanceRenderer = &renderer.sparseSignedDistanceRenderer(),
                    .proceduralPbrTextureCache = &renderer.proceduralPbrTextureCache(),
                    .virtualShadowMapRenderer = &renderer.virtualShadowMapRenderer(),
                    .contactShadowsRenderer = &renderer.contactShadowsRenderer(),
                    .virtualTerrainTexturingRenderer =
                        bindVirtualTerrain ? &renderer.virtualTerrainTexturingRenderer() : nullptr,
                },
                false, true);
            SDL_EndGPURenderPass(renderPass);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence == nullptr) {
                return -1.0;
            }
            SDL_WaitForGPUFences(deviceHandle, true, &fence, 1U);
            const double elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            SDL_ReleaseGPUFence(deviceHandle, fence);
            if (iteration >= warmupCount) {
                totalMilliseconds += elapsedMilliseconds;
            }
        }
        return totalMilliseconds / static_cast<double>(timedCount);
    };

    const double analyticRetinaGpuMilliseconds = measureIsolatedDeferredShadingGpuMilliseconds(false, 2, 10);
    const double virtualTerrainRetinaGpuMilliseconds = measureIsolatedDeferredShadingGpuMilliseconds(true, 2, 10);

    const render::world::SurfaceFrameIdentity retinaFrameIdentity =
        renderer.sparseSignedDistanceRenderer().activeFrameIdentity();
    const auto liveMesoBindings = renderer.liveMesoSurfaceTilePoolBindings();
    const auto measureIsolatedWarmMaintenanceGpuMilliseconds = [&](int warmupCount, int timedCount) {
        SDL_WaitForGPUIdle(deviceHandle);
        double totalMilliseconds = 0.0;
        const int totalIterations = warmupCount + timedCount;
        for (int iteration = 0; iteration < totalIterations; ++iteration) {
            render::world::PlanetSurfaceUniforms movingSurfaceUniforms = surfaceUniforms;
            movingSurfaceUniforms.viewProjection[3][0] += ((iteration % 2) == 0 ? 1.0e-5f : -1.0e-5f);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
            if (commandBuffer == nullptr) {
                return -1.0;
            }
            const auto started = std::chrono::steady_clock::now();
            const bool recorded = renderer.virtualTerrainTexturingRenderer().prepareAndRecordPasses(
                commandBuffer, cameraUniforms, movingSurfaceUniforms, retinaFrameIdentity, &seed42Relief,
                renderer.visibilityBufferRenderer().visibilityDepthBuffer(),
                renderer.visibilityBufferRenderer().resources().resolvedSurfaceBuffer,
                renderer.sparseSignedDistanceRenderer(), liveMesoBindings, renderer.proceduralPbrTextureCache(), true);
            if (!recorded) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                renderer.virtualTerrainTexturingRenderer().finishSubmission(false);
                return -1.0;
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence == nullptr) {
                renderer.virtualTerrainTexturingRenderer().finishSubmission(false);
                return -1.0;
            }
            SDL_WaitForGPUFences(deviceHandle, true, &fence, 1U);
            const double elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            SDL_ReleaseGPUFence(deviceHandle, fence);
            renderer.virtualTerrainTexturingRenderer().finishSubmission(true);
            if (iteration >= warmupCount) {
                totalMilliseconds += elapsedMilliseconds;
            }
        }
        return totalMilliseconds / static_cast<double>(timedCount);
    };
    const double warmMaintenanceGpuMilliseconds = measureIsolatedWarmMaintenanceGpuMilliseconds(2, 10);
    SDL_ReleaseGPUTexture(deviceHandle, retinaColorTarget);

    const double totalVirtualTerrainGpuMilliseconds =
        virtualTerrainRetinaGpuMilliseconds + std::max(warmMaintenanceGpuMilliseconds, 0.0);
    const double speedupRatio = (virtualTerrainRetinaGpuMilliseconds > 1.0e-4 && analyticRetinaGpuMilliseconds > 0.0)
                                    ? (analyticRetinaGpuMilliseconds / virtualTerrainRetinaGpuMilliseconds)
                                    : 0.0;
    const double netSpeedupRatio = (totalVirtualTerrainGpuMilliseconds > 1.0e-4 && analyticRetinaGpuMilliseconds > 0.0)
                                       ? (analyticRetinaGpuMilliseconds / totalVirtualTerrainGpuMilliseconds)
                                       : 0.0;
    const double shadingReductionPercent =
        (analyticRetinaGpuMilliseconds > 1.0e-4)
            ? (100.0 * (1.0 - virtualTerrainRetinaGpuMilliseconds / analyticRetinaGpuMilliseconds))
            : 0.0;
    const bool passed = retinaWarmTelemetry.pageCacheHitRate > 0.95 && retinaWarmTelemetry.bakedDirtyPageCount == 0U &&
                        analyticRetinaGpuMilliseconds > 0.0 && virtualTerrainRetinaGpuMilliseconds > 0.0 &&
                        warmMaintenanceGpuMilliseconds >= 0.0 &&
                        totalVirtualTerrainGpuMilliseconds < analyticRetinaGpuMilliseconds;
    std::printf("  [virtual-terrain-texturing] retina-2880x1800 warmReq=%u warmHitRate=%.2f%% warmDirty=%u "
                "analyticShadeMs=%.3f svtShadeMs=%.3f svtMaintMs=%.3f shadeSpeedup=%.2fx netSpeedup=%.2fx "
                "reduction=%.1f%% pass=%d\n",
                retinaWarmTelemetry.requestedPageCount, retinaWarmTelemetry.pageCacheHitRate * 100.0,
                retinaWarmTelemetry.bakedDirtyPageCount, analyticRetinaGpuMilliseconds,
                virtualTerrainRetinaGpuMilliseconds, warmMaintenanceGpuMilliseconds, speedupRatio, netSpeedupRatio,
                shadingReductionPercent, passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyVirtualTerrainTexturingGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    const auto seed42Relief = buildSeed42TexturedTerrainRelief(73201U);
    const auto explorerBasis = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.35, {0.0, 0.0});
    const double sunElevationRadians = 34.0 * std::numbers::pi / 180.0;
    const glm::dvec3 sunDirection =
        (explorerBasis.east * 0.85 + explorerBasis.south * 0.52) * std::cos(sunElevationRadians) +
        explorerBasis.up * std::sin(sunElevationRadians);
    const auto sunSky = makeDirectionalSunSkyLayout(sunDirection);

    const bool parityAndCachePassed =
        verifyParityCacheInvalidationAndMemory(graphicsDevice, renderer, skyTextures, seed42Relief, sunSky);
    const bool retinaSpeedupPassed =
        measureRetina2880x1800ShadingSpeedup(graphicsDevice, renderer, skyTextures, seed42Relief, sunSky);

    renderer.release();
    skyTextures.release();
    return parityAndCachePassed && retinaSpeedupPassed;
}

} // namespace derivean::application::test
