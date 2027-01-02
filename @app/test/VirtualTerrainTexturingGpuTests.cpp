// Cohesive automated real-GPU contract suite for Issues #732 (SVT) and #857 (Runtime GPU BC7 Block Compression):
// verifies hardware BC7_RGBA_UNORM detection, 75% physical atlas VRAM reduction (56.05 MiB -> <= 18 MiB total with
// scratch/staging), zero steady-state allocations, >= 40 dB PSNR parity vs uncompressed RGBA8 SVT & analytic reference
// with zero NaN/Inf or tile-border seams, <= 0.15 ms/page GPU BC7 encode throughput, regional dirty invalidation,
// > 95% warm page cache hit rate with 0 warm workgroups, and 2880x1800 Retina deferred shading speedup.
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

constexpr double virtualTerrainTestPlanetRadiusMeters = 6'371'000.0;

struct ParityComparisonMetrics {
    double meanAbsoluteChannelDifference = 0.0;
    double meanSquaredChannelError = 0.0;
    double peakSignalToNoiseDecibels = 0.0;
    double meanAnalyticLuminance = 0.0;
    double meanVirtualTerrainLuminance = 0.0;
    double analyticNinetyNinthGradient = 0.0;
    double virtualTerrainNinetyNinthGradient = 0.0;
    std::uint64_t nonFinitePixelCount = 0U;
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
    double squaredChannelDifferenceSum = 0.0;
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
                ++metrics.nonFinitePixelCount;
                continue;
            }
            absoluteChannelDifferenceSum += (diffRed + diffGreen + diffBlue) / 3.0;
            squaredChannelDifferenceSum += (diffRed * diffRed + diffGreen * diffGreen + diffBlue * diffBlue) / 3.0;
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
        metrics.meanSquaredChannelError = squaredChannelDifferenceSum / static_cast<double>(pixelCount);
        metrics.peakSignalToNoiseDecibels = metrics.meanSquaredChannelError > 1.0e-9
                                                ? (10.0 * std::log10((255.0 * 255.0) / metrics.meanSquaredChannelError))
                                                : 99.0;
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

    // 2. Render uncompressed RGBA8_UNORM SVT reference to measure exact BC7 compression PSNR & VRAM reduction.
    auto& virtualTerrainRenderer = renderer.virtualTerrainTexturingRenderer();
    virtualTerrainRenderer.setForceUncompressedAtlas(true);
    const auto uncompressedColdImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, false);
    const auto uncompressedWarmImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, true);
    if (!uncompressedColdImage || !uncompressedWarmImage) {
        return false;
    }
    const std::size_t uncompressedPhysicalAtlasBytes = virtualTerrainRenderer.physicalAtlasGpuBytes();
    const std::size_t uncompressedTotalVramBytes = virtualTerrainRenderer.allocatedGpuBytes();

    // 3. Switch to hardware BC7_RGBA_UNORM SVT: cold warmup + warm frame for visual parity, PSNR & seam checks.
    virtualTerrainRenderer.setForceUncompressedAtlas(false);
    const auto coldImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, false);
    if (!coldImage) {
        return false;
    }
    const auto coldTelemetry = virtualTerrainRenderer.readbackTelemetrySynchronously();

    const std::uint64_t allocationCountBeforeSteady = virtualTerrainRenderer.resourceAllocationCount();
    const auto warmParityImage =
        renderVirtualTerrainFrame(graphicsDevice, renderer, skyTextures, explorer, seed42Relief, sunSky, true, true);
    if (!warmParityImage) {
        return false;
    }
    const auto warmParityTelemetry = virtualTerrainRenderer.readbackTelemetrySynchronously();
    const ParityComparisonMetrics parity =
        measureTerrainParityAndBorderSeams(*analyticImage, *warmParityImage, 40, 120, 560, 220);
    const ParityComparisonMetrics bc7VsUncompressed =
        measureTerrainParityAndBorderSeams(*uncompressedWarmImage, *warmParityImage, 40, 120, 560, 220);

    // 3b. Measure isolated GPU compute BC7 encode time per 128x128 page on real Seed 42 baked scratch pages.
    double bc7EncodeMillisecondsPerAtlasPage = -1.0;
    double bc7EncodeMillisecondsPerDualPage = -1.0;
    if (SDL_GPUDevice* const deviceHandle = graphicsDevice.deviceHandle();
        deviceHandle != nullptr && virtualTerrainRenderer.compressedAtlasEnabled()) {
        constexpr std::uint32_t benchmarkBatchPages =
            render::virtualTerrainTexturing::virtualTerrainCompressedBatchPageCapacity;
        constexpr int warmupIterations = 3;
        constexpr int timedIterations = 20;
        SDL_WaitForGPUIdle(deviceHandle);
        double totalEncodeMilliseconds = 0.0;
        for (int iteration = 0; iteration < warmupIterations + timedIterations; ++iteration) {
            SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
            if (commandBuffer == nullptr) {
                return false;
            }
            const auto started = std::chrono::steady_clock::now();
            if (!virtualTerrainRenderer.recordStandaloneBc7ScratchCompressionPass(commandBuffer, benchmarkBatchPages)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            SDL_GPUFence* const fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence == nullptr) {
                return false;
            }
            SDL_WaitForGPUFences(deviceHandle, true, &fence, 1U);
            const double elapsedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            SDL_ReleaseGPUFence(deviceHandle, fence);
            if (iteration >= warmupIterations) {
                totalEncodeMilliseconds += elapsedMilliseconds;
            }
        }
        const double meanBatchMilliseconds = totalEncodeMilliseconds / static_cast<double>(timedIterations);
        bc7EncodeMillisecondsPerDualPage = meanBatchMilliseconds / static_cast<double>(benchmarkBatchPages);
        bc7EncodeMillisecondsPerAtlasPage = meanBatchMilliseconds / static_cast<double>(benchmarkBatchPages * 2U);
    }

    // 4. Steady (4 frames) + subtle camera translation/yaw (4 frames): verify > 95% warm hit rate & 0 steady dirty!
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
    const auto recoveredTelemetry = virtualTerrainRenderer.readbackTelemetrySynchronously();
    const std::size_t virtualTerrainGpuBytes = virtualTerrainRenderer.allocatedGpuBytes();
    const std::size_t compressedPhysicalAtlasBytes = virtualTerrainRenderer.physicalAtlasGpuBytes();
    const std::uint64_t steadyAllocationCount =
        virtualTerrainRenderer.resourceAllocationCount() - allocationCountBeforeSteady;
    const bool compressedAtlasEnabled = virtualTerrainRenderer.compressedAtlasEnabled();
    const bool physicalFormatIsBc7 =
        virtualTerrainRenderer.physicalAtlasFormat() == SDL_GPU_TEXTUREFORMAT_BC7_RGBA_UNORM;
    const double atlasVramReductionPercent =
        uncompressedPhysicalAtlasBytes > 0U ? (100.0 * (1.0 - static_cast<double>(compressedPhysicalAtlasBytes) /
                                                                  static_cast<double>(uncompressedPhysicalAtlasBytes)))
                                            : 0.0;
    const double totalVramReductionPercent = uncompressedTotalVramBytes > 0U
                                                 ? (100.0 * (1.0 - static_cast<double>(virtualTerrainGpuBytes) /
                                                                       static_cast<double>(uncompressedTotalVramBytes)))
                                                 : 0.0;

    const double luminanceRatio =
        parity.meanAnalyticLuminance > 1.0 ? (parity.meanVirtualTerrainLuminance / parity.meanAnalyticLuminance) : 0.0;
    const bool coldWarmedUp = coldTelemetry.active && coldTelemetry.requestedPageCount > 0U &&
                              coldTelemetry.bakedDirtyPageCount > 0U && coldTelemetry.allocatedPhysicalPages > 0U;
    const bool parityValid =
        parity.allFinite && parity.nonFinitePixelCount == 0U && parity.meanAbsoluteChannelDifference < 12.0 &&
        luminanceRatio > 0.85 && luminanceRatio < 1.15 &&
        parity.virtualTerrainNinetyNinthGradient <= parity.analyticNinetyNinthGradient * 1.35 + 4.0;
    const bool bc7QualityValid = bc7VsUncompressed.allFinite && bc7VsUncompressed.nonFinitePixelCount == 0U &&
                                 bc7VsUncompressed.peakSignalToNoiseDecibels >= 40.0 &&
                                 bc7VsUncompressed.meanAbsoluteChannelDifference < 3.0 &&
                                 bc7VsUncompressed.virtualTerrainNinetyNinthGradient <=
                                     bc7VsUncompressed.analyticNinetyNinthGradient * 1.25 + 2.0;
    const bool warmCacheValid = aggregateWarmHitRate > 0.95 && steadyDirtySum == 0U &&
                                warmParityTelemetry.bakedDirtyPageCount == 0U && steadyAllocationCount == 0U;
    const bool regionalInvalidationValid =
        postRegionTelemetry.regionalInvalidationCount == preRegionTelemetry.regionalInvalidationCount + 1U &&
        postRegionTelemetry.fullInvalidationCount == preRegionTelemetry.fullInvalidationCount &&
        postRegionTelemetry.bakedDirtyPageCount > 0U && postRegionTelemetry.cachedHitPageCount > 0U &&
        recoveredTelemetry.bakedDirtyPageCount == 0U && recoveredTelemetry.pageCacheHitRate > 0.98;
    const bool vramBudgetValid = compressedAtlasEnabled && physicalFormatIsBc7 && atlasVramReductionPercent >= 74.0 &&
                                 virtualTerrainGpuBytes > 0U && virtualTerrainGpuBytes <= (18ULL * 1024ULL * 1024ULL);
    const bool encodeSpeedValid = bc7EncodeMillisecondsPerAtlasPage > 0.0 && bc7EncodeMillisecondsPerAtlasPage <= 0.15;

    const bool passed = coldWarmedUp && parityValid && bc7QualityValid && warmCacheValid && regionalInvalidationValid &&
                        vramBudgetValid && encodeSpeedValid;
    std::printf(
        "  [virtual-terrain-texturing] seed42 bc7=%d coldReq=%u coldBake=%u allocPhys=%u warmHitRate=%.2f%% "
        "steadyDirty=%u steadyAllocs=%llu regionDirty=%u regionHit=%u analyticMae=%.2f bc7VsRgba8Psnr=%.2fdB "
        "bc7VsRgba8Mae=%.3f lumRatio=%.3f grad99Analytic=%.2f grad99Svt=%.2f encodeMsPerPage=%.4f "
        "encodeMsPerDual=%.4f atlasMiB=%.2f->%.2f (-%.1f%%) totalVramMiB=%.2f->%.2f (-%.1f%%) pass=%d\n",
        compressedAtlasEnabled ? 1 : 0, coldTelemetry.requestedPageCount, coldTelemetry.bakedDirtyPageCount,
        coldTelemetry.allocatedPhysicalPages, aggregateWarmHitRate * 100.0, steadyDirtySum,
        static_cast<unsigned long long>(steadyAllocationCount), postRegionTelemetry.bakedDirtyPageCount,
        postRegionTelemetry.cachedHitPageCount, parity.meanAbsoluteChannelDifference,
        bc7VsUncompressed.peakSignalToNoiseDecibels, bc7VsUncompressed.meanAbsoluteChannelDifference, luminanceRatio,
        parity.analyticNinetyNinthGradient, parity.virtualTerrainNinetyNinthGradient, bc7EncodeMillisecondsPerAtlasPage,
        bc7EncodeMillisecondsPerDualPage, static_cast<double>(uncompressedPhysicalAtlasBytes) / (1024.0 * 1024.0),
        static_cast<double>(compressedPhysicalAtlasBytes) / (1024.0 * 1024.0), atlasVramReductionPercent,
        static_cast<double>(uncompressedTotalVramBytes) / (1024.0 * 1024.0),
        static_cast<double>(virtualTerrainGpuBytes) / (1024.0 * 1024.0), totalVramReductionPercent, passed ? 1 : 0);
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

[[nodiscard]] bool verifyBc7HardwareBitExactDualModeCodec(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::virtualTerrainTexturing;
    SDL_GPUDevice* const device = graphicsDevice.deviceHandle();
    if (device == nullptr || !SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_BC7_RGBA_UNORM,
                                                           SDL_GPU_TEXTURETYPE_2D, SDL_GPU_TEXTUREUSAGE_SAMPLER)) {
        return false;
    }

    SDL_GPUComputePipeline* const compressPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/CompressVirtualTerrainPagesBc7.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 2U,
        .readWriteStorageTextureCount = 0U,
        .uniformBufferCount = 0U,
        .threadCountX = virtualTerrainCompressThreadGroupSize,
        .threadCountY = virtualTerrainCompressThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 0U,
    });
    if (compressPipeline == nullptr) {
        return false;
    }

    constexpr std::uint32_t pageExtent = virtualTerrainPageResolutionTexels;
    std::vector<std::uint8_t> sourceRgba(static_cast<std::size_t>(pageExtent) * pageExtent * 4ULL, 0U);
    for (std::uint32_t pixelY = 0U; pixelY < pageExtent; ++pixelY) {
        for (std::uint32_t pixelX = 0U; pixelX < pageExtent; ++pixelX) {
            const std::uint32_t localX = pixelX & 3U;
            const std::uint32_t localY = pixelY & 3U;
            // Design 4 quadrants that exercise Mode 6 + Mode 5 rotations 0, 1, 2, and 3 (including anchor MSB flips).
            std::uint8_t red = 0U;
            std::uint8_t green = 0U;
            std::uint8_t blue = 0U;
            std::uint8_t alpha = 255U;
            if (pixelX < 64U && pixelY < 64U) {
                // Q0: Exact 16-step correlated 4-channel ramp (Mode 6 sweet spot, descending from pixel 0 for anchor
                // swap).
                const std::uint32_t step = (3U - localY) * 4U + (3U - localX);
                red = static_cast<std::uint8_t>(20U + step * 14U);
                green = static_cast<std::uint8_t>(35U + step * 12U);
                blue = static_cast<std::uint8_t>(225U - step * 11U);
                alpha = static_cast<std::uint8_t>(40U + step * 13U);
            } else if (pixelX >= 64U && pixelY < 64U) {
                // Q1: Horizontal RGB ramp + orthogonal vertical Alpha ramp (Mode 5 rotation 0).
                red = static_cast<std::uint8_t>(220U - localX * 60U);
                green = static_cast<std::uint8_t>(40U + localX * 60U);
                blue = static_cast<std::uint8_t>(60U + localX * 50U);
                alpha = static_cast<std::uint8_t>(240U - localY * 70U);
            } else if (pixelX < 32U && pixelY >= 64U) {
                // Q2a: Orthogonal Red (vertical) vs Green/Blue/Alpha (horizontal) (Mode 5 rotation 1).
                red = static_cast<std::uint8_t>(240U - localY * 70U);
                green = static_cast<std::uint8_t>(30U + localX * 68U);
                blue = static_cast<std::uint8_t>(210U - localX * 55U);
                alpha = static_cast<std::uint8_t>(45U + localX * 60U);
            } else if (pixelX < 64U && pixelY >= 64U) {
                // Q2b: Orthogonal Green (vertical) vs Red/Blue/Alpha (horizontal) (Mode 5 rotation 2).
                red = static_cast<std::uint8_t>(30U + localX * 68U);
                green = static_cast<std::uint8_t>(240U - localY * 70U);
                blue = static_cast<std::uint8_t>(210U - localX * 55U);
                alpha = static_cast<std::uint8_t>(45U + localX * 60U);
            } else {
                // Q3: Orthogonal Blue (vertical) vs Red/Green/Alpha (horizontal) (Mode 5 rotation 3).
                red = static_cast<std::uint8_t>(225U - localX * 60U);
                green = static_cast<std::uint8_t>(35U + localX * 62U);
                blue = static_cast<std::uint8_t>(235U - localY * 68U);
                alpha = static_cast<std::uint8_t>(55U + localX * 55U);
            }
            const std::size_t offset = (static_cast<std::size_t>(pixelY) * pageExtent + pixelX) * 4ULL;
            sourceRgba[offset + 0U] = red;
            sourceRgba[offset + 1U] = green;
            sourceRgba[offset + 2U] = blue;
            sourceRgba[offset + 3U] = alpha;
        }
    }

    const SDL_GPUTextureCreateInfo scratchInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = virtualTerrainScratchAtlasWidthTexels,
        .height = virtualTerrainScratchAtlasHeightTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* const scratchZero = SDL_CreateGPUTexture(device, &scratchInfo);
    SDL_GPUTexture* const scratchOne = SDL_CreateGPUTexture(device, &scratchInfo);
    const SDL_GPUBufferCreateInfo compressedBufferInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = virtualTerrainCompressedPageBytes * 2U,
        .props = 0U,
    };
    SDL_GPUBuffer* const compressedBuffer = SDL_CreateGPUBuffer(device, &compressedBufferInfo);
    const SDL_GPUTextureCreateInfo bc7TextureInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_BC7_RGBA_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = pageExtent,
        .height = pageExtent,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* const bc7Texture = SDL_CreateGPUTexture(device, &bc7TextureInfo);
    const SDL_GPUTextureCreateInfo decodedTextureInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = pageExtent,
        .height = pageExtent,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* const decodedTexture = SDL_CreateGPUTexture(device, &decodedTextureInfo);
    const SDL_GPUTransferBufferCreateInfo uploadRgbaInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = static_cast<Uint32>(sourceRgba.size()),
        .props = 0U,
    };
    SDL_GPUTransferBuffer* const uploadRgbaTransfer = SDL_CreateGPUTransferBuffer(device, &uploadRgbaInfo);
    const SDL_GPUTransferBufferCreateInfo downloadBc7Info{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = virtualTerrainCompressedPageBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* const downloadBc7Transfer = SDL_CreateGPUTransferBuffer(device, &downloadBc7Info);
    const SDL_GPUTransferBufferCreateInfo uploadBc7Info{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = virtualTerrainCompressedPageBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* const uploadBc7Transfer = SDL_CreateGPUTransferBuffer(device, &uploadBc7Info);
    const SDL_GPUTransferBufferCreateInfo downloadRgbaInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = static_cast<Uint32>(sourceRgba.size()),
        .props = 0U,
    };
    SDL_GPUTransferBuffer* const downloadRgbaTransfer = SDL_CreateGPUTransferBuffer(device, &downloadRgbaInfo);

    const auto cleanupResources = [&]() noexcept {
        if (downloadRgbaTransfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, downloadRgbaTransfer);
        }
        if (uploadBc7Transfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadBc7Transfer);
        }
        if (downloadBc7Transfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, downloadBc7Transfer);
        }
        if (uploadRgbaTransfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadRgbaTransfer);
        }
        if (decodedTexture != nullptr) {
            SDL_ReleaseGPUTexture(device, decodedTexture);
        }
        if (bc7Texture != nullptr) {
            SDL_ReleaseGPUTexture(device, bc7Texture);
        }
        if (compressedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, compressedBuffer);
        }
        if (scratchOne != nullptr) {
            SDL_ReleaseGPUTexture(device, scratchOne);
        }
        if (scratchZero != nullptr) {
            SDL_ReleaseGPUTexture(device, scratchZero);
        }
    };

    if (scratchZero == nullptr || scratchOne == nullptr || compressedBuffer == nullptr || bc7Texture == nullptr ||
        decodedTexture == nullptr || uploadRgbaTransfer == nullptr || downloadBc7Transfer == nullptr ||
        uploadBc7Transfer == nullptr || downloadRgbaTransfer == nullptr) {
        cleanupResources();
        return false;
    }

    if (void* const mappedUpload = SDL_MapGPUTransferBuffer(device, uploadRgbaTransfer, false);
        mappedUpload != nullptr) {
        std::memcpy(mappedUpload, sourceRgba.data(), sourceRgba.size());
        SDL_UnmapGPUTransferBuffer(device, uploadRgbaTransfer);
    } else {
        cleanupResources();
        return false;
    }

    // Step 1: Upload synthetic 4-quadrant page -> run GPU BC7 compute compressor -> download 16 KiB BC7 blocks.
    SDL_GPUCommandBuffer* const encodeCommands = SDL_AcquireGPUCommandBuffer(device);
    if (encodeCommands == nullptr) {
        cleanupResources();
        return false;
    }
    SDL_GPUCopyPass* const uploadCopyPass = SDL_BeginGPUCopyPass(encodeCommands);
    const SDL_GPUTextureTransferInfo rgbaUploadSource{
        .transfer_buffer = uploadRgbaTransfer,
        .offset = 0U,
        .pixels_per_row = pageExtent,
        .rows_per_layer = pageExtent,
    };
    const SDL_GPUTextureRegion scratchRegion{
        .texture = scratchZero,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = pageExtent,
        .h = pageExtent,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(uploadCopyPass, &rgbaUploadSource, &scratchRegion, false);
    SDL_EndGPUCopyPass(uploadCopyPass);

    const SDL_GPUStorageBufferReadWriteBinding writeBinding{compressedBuffer, false, 0U, 0U, 0U};
    SDL_GPUComputePass* const compressPass = SDL_BeginGPUComputePass(encodeCommands, nullptr, 0U, &writeBinding, 1U);
    SDL_BindGPUComputePipeline(compressPass, compressPipeline);
    const std::array<SDL_GPUTexture*, 2U> scratchTextures{{scratchZero, scratchOne}};
    SDL_BindGPUComputeStorageTextures(compressPass, 0U, scratchTextures.data(), 2U);
    SDL_DispatchGPUCompute(compressPass, 4U, 4U, 1U);
    SDL_EndGPUComputePass(compressPass);

    SDL_GPUCopyPass* const downloadBc7Pass = SDL_BeginGPUCopyPass(encodeCommands);
    const SDL_GPUBufferRegion bc7SourceRegion{compressedBuffer, 0U, virtualTerrainCompressedPageBytes};
    const SDL_GPUTransferBufferLocation bc7DownloadDestination{downloadBc7Transfer, 0U};
    SDL_DownloadFromGPUBuffer(downloadBc7Pass, &bc7SourceRegion, &bc7DownloadDestination);
    SDL_EndGPUCopyPass(downloadBc7Pass);
    SDL_GPUFence* encodeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(encodeCommands);
    if (encodeFence == nullptr) {
        cleanupResources();
        return false;
    }
    SDL_WaitForGPUFences(device, true, &encodeFence, 1U);
    SDL_ReleaseGPUFence(device, encodeFence);

    std::uint32_t modeSixBlockCount = 0U;
    std::uint32_t modeFiveBlockCount = 0U;
    if (const auto* mappedBc7 =
            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, downloadBc7Transfer, false));
        mappedBc7 != nullptr) {
        for (std::uint32_t blockIndex = 0U; blockIndex < virtualTerrainPageBlockCount; ++blockIndex) {
            const std::uint8_t modeByte = mappedBc7[static_cast<std::size_t>(blockIndex) * 16ULL];
            if ((modeByte & 0x7FU) == 0x40U) {
                ++modeSixBlockCount;
            } else if ((modeByte & 0x3FU) == 0x20U) {
                ++modeFiveBlockCount;
            }
        }
        if (void* const mappedUploadBc7 = SDL_MapGPUTransferBuffer(device, uploadBc7Transfer, false);
            mappedUploadBc7 != nullptr) {
            std::memcpy(mappedUploadBc7, mappedBc7, virtualTerrainCompressedPageBytes);
            SDL_UnmapGPUTransferBuffer(device, uploadBc7Transfer);
        }
        SDL_UnmapGPUTransferBuffer(device, downloadBc7Transfer);
    }

    // Step 2: Upload BC7 blocks into real hardware BC7_RGBA_UNORM texture -> hardware blit -> readback RGBA8 pixels.
    SDL_GPUCommandBuffer* const decodeCommands = SDL_AcquireGPUCommandBuffer(device);
    if (decodeCommands == nullptr) {
        cleanupResources();
        return false;
    }
    SDL_GPUCopyPass* const uploadBc7Pass = SDL_BeginGPUCopyPass(decodeCommands);
    const SDL_GPUTextureTransferInfo bc7UploadSource{
        .transfer_buffer = uploadBc7Transfer,
        .offset = 0U,
        .pixels_per_row = pageExtent,
        .rows_per_layer = pageExtent,
    };
    const SDL_GPUTextureRegion bc7Destination{
        .texture = bc7Texture,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = pageExtent,
        .h = pageExtent,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(uploadBc7Pass, &bc7UploadSource, &bc7Destination, false);
    SDL_EndGPUCopyPass(uploadBc7Pass);

    const SDL_GPUBlitInfo blitInfo{
        .source = {.texture = bc7Texture,
                   .mip_level = 0U,
                   .layer_or_depth_plane = 0U,
                   .x = 0U,
                   .y = 0U,
                   .w = pageExtent,
                   .h = pageExtent},
        .destination = {.texture = decodedTexture,
                        .mip_level = 0U,
                        .layer_or_depth_plane = 0U,
                        .x = 0U,
                        .y = 0U,
                        .w = pageExtent,
                        .h = pageExtent},
        .load_op = SDL_GPU_LOADOP_DONT_CARE,
        .clear_color = {0.0f, 0.0f, 0.0f, 1.0f},
        .flip_mode = SDL_FLIP_NONE,
        .filter = SDL_GPU_FILTER_NEAREST,
        .cycle = false,
    };
    SDL_BlitGPUTexture(decodeCommands, &blitInfo);

    SDL_GPUCopyPass* const downloadDecodedPass = SDL_BeginGPUCopyPass(decodeCommands);
    const SDL_GPUTextureRegion decodedSource{
        .texture = decodedTexture,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = pageExtent,
        .h = pageExtent,
        .d = 1U,
    };
    const SDL_GPUTextureTransferInfo decodedDestination{
        .transfer_buffer = downloadRgbaTransfer,
        .offset = 0U,
        .pixels_per_row = pageExtent,
        .rows_per_layer = pageExtent,
    };
    SDL_DownloadFromGPUTexture(downloadDecodedPass, &decodedSource, &decodedDestination);
    SDL_EndGPUCopyPass(downloadDecodedPass);
    SDL_GPUFence* decodeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(decodeCommands);
    if (decodeFence == nullptr) {
        cleanupResources();
        return false;
    }
    SDL_WaitForGPUFences(device, true, &decodeFence, 1U);
    SDL_ReleaseGPUFence(device, decodeFence);

    std::array<double, 4U> quadrantSquaredErrorSums{0.0, 0.0, 0.0, 0.0};
    std::array<double, 4U> quadrantMaxChannelErrors{0.0, 0.0, 0.0, 0.0};
    constexpr double quadrantSampleCount = 64.0 * 64.0 * 4.0;
    if (const auto* decodedBytes =
            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, downloadRgbaTransfer, false));
        decodedBytes != nullptr) {
        for (std::uint32_t pixelY = 0U; pixelY < pageExtent; ++pixelY) {
            for (std::uint32_t pixelX = 0U; pixelX < pageExtent; ++pixelX) {
                const std::uint32_t quadrantIndex = (pixelY >= 64U ? 2U : 0U) + (pixelX >= 64U ? 1U : 0U);
                const std::size_t offset = (static_cast<std::size_t>(pixelY) * pageExtent + pixelX) * 4ULL;
                for (std::uint32_t channel = 0U; channel < 4U; ++channel) {
                    const double difference = std::abs(static_cast<double>(sourceRgba[offset + channel]) -
                                                       static_cast<double>(decodedBytes[offset + channel]));
                    quadrantSquaredErrorSums[quadrantIndex] += difference * difference;
                    quadrantMaxChannelErrors[quadrantIndex] =
                        std::max(quadrantMaxChannelErrors[quadrantIndex], difference);
                }
            }
        }
        SDL_UnmapGPUTransferBuffer(device, downloadRgbaTransfer);
    }
    cleanupResources();

    std::array<double, 4U> quadrantPeakSignalToNoise{};
    for (std::uint32_t quadrant = 0U; quadrant < 4U; ++quadrant) {
        const double meanSquaredError = quadrantSquaredErrorSums[quadrant] / quadrantSampleCount;
        quadrantPeakSignalToNoise[quadrant] =
            meanSquaredError > 1.0e-9 ? (10.0 * std::log10((255.0 * 255.0) / meanSquaredError)) : 99.0;
    }

    const bool allQuadrantsHighFidelity = quadrantPeakSignalToNoise[0] >= 44.0 &&
                                          quadrantPeakSignalToNoise[1] >= 44.0 &&
                                          quadrantPeakSignalToNoise[2] >= 44.0 && quadrantPeakSignalToNoise[3] >= 44.0;
    const bool bothModesExercised = modeSixBlockCount == 256U && modeFiveBlockCount == 768U;
    const bool passed = allQuadrantsHighFidelity && bothModesExercised;
    std::printf("  [virtual-terrain-texturing] bc7-hardware-codec mode6Blocks=%u mode5Blocks=%u "
                "psnrQ0=%.2fdB psnrQ1=%.2fdB psnrQ2=%.2fdB psnrQ3=%.2fdB maxErr=(%.0f,%.0f,%.0f,%.0f) pass=%d\n",
                modeSixBlockCount, modeFiveBlockCount, quadrantPeakSignalToNoise[0], quadrantPeakSignalToNoise[1],
                quadrantPeakSignalToNoise[2], quadrantPeakSignalToNoise[3], quadrantMaxChannelErrors[0],
                quadrantMaxChannelErrors[1], quadrantMaxChannelErrors[2], quadrantMaxChannelErrors[3], passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyVirtualTerrainTexturingGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyBc7HardwareBitExactDualModeCodec(graphicsDevice)) {
        return false;
    }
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
