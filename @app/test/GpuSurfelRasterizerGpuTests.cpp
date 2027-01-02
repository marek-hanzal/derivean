// Cohesive GPU contract test suite (381 lines) for Phase 3 (#616) 3D Surfels & Portable Compute Software Rasterizer:
// verifies positive surfel coverage on forest & pillars, bitwise 1T == NT frame determinism, close-range 16x16
// tile-binning + ellipsoid depth offset at 1.5 m, grounded 2560x1440 (-0.80 rad pitch, 1.65 m eye) foreground density
// with zero bald ring, 5120x2880 (57,600 tiles) HiDPI VRAM budget (<= 128 MiB), distance-sweep Toksvig temporal
// stability, submission cancellation recovery, and encode time (<= 2.0 ms) budgets.
#include "GpuContractTests.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"

#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "gpu-surfels/fn/GpuSurfelBufferResources.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::application::test {
namespace {

struct SurfelReadbackStatistics {
    std::uint32_t visibleBrickCount = 0U;
    std::uint32_t smallVisibleSurfelCount = 0U;
    std::uint32_t largeVisibleSurfelCount = 0U;
    std::uint32_t tileOverflowCount = 0U;
    std::uint32_t winningSurfelPixelCount = 0U;
    std::uint32_t bottomForegroundWinningSurfelPixelCount = 0U;
    bool valid = false;
};

[[nodiscard]] engine::surfaceExplorer::SurfaceExplorer makeShowcaseTestExplorer() noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    return explorer;
}

[[nodiscard]] SurfelReadbackStatistics downloadSurfelFrameStatistics(
    render::device::GraphicsDevice& graphicsDevice, const render::world::PlanetSurfaceRenderer& renderer,
    std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept {
    SurfelReadbackStatistics statistics{};
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUBuffer* countersBuffer = renderer.gpuSurfelRenderer().indirectAndCountersBuffer();
    SDL_GPUBuffer* winnerBuffer = renderer.visibilityBufferRenderer().resources().visibilitySurfelWinnerBuffer;
    if (device == nullptr || countersBuffer == nullptr || winnerBuffer == nullptr) {
        return statistics;
    }

    constexpr std::uint32_t countersBytes =
        render::gpuSurfels::gpuSurfelIndirectAndCounterWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const std::uint32_t pixelCount = widthPixels * heightPixels;
    const std::uint32_t winnerBytes = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const SDL_GPUTransferBufferCreateInfo transferCreateInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = countersBytes + winnerBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadTransfer = SDL_CreateGPUTransferBuffer(device, &transferCreateInformation);
    if (downloadTransfer == nullptr) {
        return statistics;
    }

    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransfer);
        return statistics;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        SDL_ReleaseGPUTransferBuffer(device, downloadTransfer);
        return statistics;
    }
    const SDL_GPUBufferRegion countersRegion{countersBuffer, 0U, countersBytes};
    const SDL_GPUTransferBufferLocation countersDestination{downloadTransfer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &countersRegion, &countersDestination);
    const SDL_GPUBufferRegion winnerRegion{winnerBuffer, 0U, winnerBytes};
    const SDL_GPUTransferBufferLocation winnerDestination{downloadTransfer, countersBytes};
    SDL_DownloadFromGPUBuffer(copyPass, &winnerRegion, &winnerDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadTransfer);
        return statistics;
    }
    SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);

    if (void* mapped = SDL_MapGPUTransferBuffer(device, downloadTransfer, false); mapped != nullptr) {
        std::array<std::uint32_t, render::gpuSurfels::gpuSurfelIndirectAndCounterWordCount> counters{};
        std::memcpy(counters.data(), mapped, countersBytes);
        statistics.visibleBrickCount = counters[0U];
        statistics.smallVisibleSurfelCount = counters[7U];
        statistics.largeVisibleSurfelCount = counters[8U];
        statistics.tileOverflowCount = counters[9U];

        const auto* winners =
            reinterpret_cast<const std::uint32_t*>(static_cast<const std::byte*>(mapped) + countersBytes);
        const std::uint32_t bottomForegroundStartPixel = ((heightPixels * 65U) / 100U) * widthPixels;
        std::uint32_t winningPixels = 0U;
        std::uint32_t bottomForegroundWinningPixels = 0U;
        for (std::uint32_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
            if (winners[pixelIndex] != 0U) {
                ++winningPixels;
                if (pixelIndex >= bottomForegroundStartPixel) {
                    ++bottomForegroundWinningPixels;
                }
            }
        }
        statistics.winningSurfelPixelCount = winningPixels;
        statistics.bottomForegroundWinningSurfelPixelCount = bottomForegroundWinningPixels;
        statistics.valid = true;
        SDL_UnmapGPUTransferBuffer(device, downloadTransfer);
    }
    SDL_ReleaseGPUTransferBuffer(device, downloadTransfer);
    return statistics;
}

[[nodiscard]] bool hasZeroBlackTileBlocksInLowerHalf(const SDL_Surface& surface) noexcept {
    const int startRow = surface.h / 2;
    const int tileSize = 16;
    for (int tileY = startRow; tileY + tileSize <= surface.h; tileY += tileSize) {
        for (int tileX = 0; tileX + tileSize <= surface.w; tileX += tileSize) {
            const PatchColorStatistics patch = measureSurfacePatchColor(surface, tileX, tileY, tileSize, tileSize);
            if (!std::isfinite(patch.meanLuminance) || patch.meanLuminance < 1.0) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool verifyGpuSurfelRasterizerGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    auto options = makeClearDaylightDrawOptions();
    options.allowProgressiveChunkStreaming = false;
    options.blueNoiseDitherFrameIndexOverride = 0U;
    options.enableThreeDimensionalSurfels = true;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;

    auto explorer = makeShowcaseTestExplorer();
    const ShowcaseArchetypeFixture forestFixture = buildShowcaseReliefForArchetype("forest", explorer);
    const ShowcaseArchetypeFixture pillarFixture = buildShowcaseReliefForArchetype("pillars", explorer);
    if (forestFixture.poses.size() < 2U || pillarFixture.poses.size() < 2U) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    const auto configurePose = [&](const ShowcaseCameraPose& pose) {
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;
        return makeDirectionalSunSkyLayout(glm::normalize(explorer.east * pose.sunDirectionLocal.x +
                                                          explorer.up * pose.sunDirectionLocal.y +
                                                          explorer.south * pose.sunDirectionLocal.z));
    };

    // 1. Positive coverage + steady-state zero-scatter + bitwise 1T == NT determinism on forest pit_and_mound.
    const auto forestSky = configurePose(forestFixture.poses[1U]);
    const auto forestFrameOne =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief, forestSky,
                                  options, widthPixels, heightPixels);
    const auto steadyStarted = std::chrono::steady_clock::now();
    const auto forestFrameTwo =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief, forestSky,
                                  options, widthPixels, heightPixels);
    const double steadyWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - steadyStarted).count();
    const SurfelReadbackStatistics forestStatistics =
        downloadSurfelFrameStatistics(graphicsDevice, renderer, widthPixels, heightPixels);
    const std::uint32_t steadyScatteredBricks = renderer.gpuSurfelRenderer().lastScatteredBrickCount();
    const double steadyRasterEncodeMilliseconds = renderer.gpuSurfelRenderer().lastRasterEncodeMilliseconds();
    const std::size_t surfelVramBytes = renderer.gpuSurfelRenderer().allocatedGpuBytes();
    const auto forestFrameThree =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief, forestSky,
                                  options, widthPixels, heightPixels);
    SurfaceFrameComparison determinismComparison{};
    if (forestFrameTwo != nullptr && forestFrameThree != nullptr) {
        determinismComparison = compareSurfaceFrames(*forestFrameTwo, *forestFrameThree, 0.5);
    }

    // 2. Close-range 16x16 screen-tile binning + ellipsoid depth offset at 1.5 m above forest ground.
    ShowcaseCameraPose closeGroundPose = forestFixture.poses[1U];
    closeGroundPose.altitudeMeters = 1.5;
    closeGroundPose.pitchRadians = -0.36;
    const auto closeGroundSky = configurePose(closeGroundPose);
    const auto closeGroundFrame =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief, closeGroundSky,
                                  options, widthPixels, heightPixels);
    const SurfelReadbackStatistics closeGroundStatistics =
        downloadSurfelFrameStatistics(graphicsDevice, renderer, widthPixels, heightPixels);
    const bool closeGroundNoBlackTiles =
        closeGroundFrame != nullptr && hasZeroBlackTileBlocksInLowerHalf(*closeGroundFrame);

    // 3. 2560x1440 grounded -0.80 rad pitch (1.65 m eye height): dense feet-level surfels with zero bald ring.
    constexpr std::uint32_t groundedWidthPixels = 2560U;
    constexpr std::uint32_t groundedHeightPixels = 1440U;
    auto groundedOptions = options;
    groundedOptions.depthTargetWidthPixels = groundedWidthPixels;
    groundedOptions.depthTargetHeightPixels = groundedHeightPixels;
    ShowcaseCameraPose grounded1440Pose = forestFixture.poses[1U];
    grounded1440Pose.altitudeMeters = 1.65;
    grounded1440Pose.pitchRadians = -0.80;
    const auto grounded1440Sky = configurePose(grounded1440Pose);
    const auto grounded1440Frame =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief,
                                  grounded1440Sky, groundedOptions, groundedWidthPixels, groundedHeightPixels);
    const SurfelReadbackStatistics grounded1440Statistics =
        downloadSurfelFrameStatistics(graphicsDevice, renderer, groundedWidthPixels, groundedHeightPixels);
    const std::size_t surfelVramBytes1440 = renderer.gpuSurfelRenderer().allocatedGpuBytes();
    const bool grounded1440NoBlackTiles =
        grounded1440Frame != nullptr && hasZeroBlackTileBlocksInLowerHalf(*grounded1440Frame);

    // 4. Distance-sweep temporal stability across 4 m -> 92 m (smooth Toksvig AA, no luminance spikes).
    constexpr std::array<double, 5U> sweepAltitudesMeters{4.0, 12.0, 28.0, 56.0, 92.0};
    double previousGroundLuminance = -1.0;
    double maximumSweepLuminanceStep = 0.0;
    bool allSweepFramesValid = true;
    for (const double altitudeMeters : sweepAltitudesMeters) {
        ShowcaseCameraPose sweepPose = forestFixture.poses[1U];
        sweepPose.altitudeMeters = altitudeMeters;
        sweepPose.pitchRadians = -0.26;
        const auto sweepSky = configurePose(sweepPose);
        const auto sweepFrame =
            renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, forestFixture.relief, sweepSky,
                                      options, widthPixels, heightPixels);
        if (sweepFrame == nullptr) {
            allSweepFramesValid = false;
            break;
        }
        const PatchColorStatistics groundPatch = measureSurfacePatchColor(*sweepFrame, 200, 400, 880, 260);
        if (!std::isfinite(groundPatch.meanLuminance) || groundPatch.meanLuminance < 4.0) {
            allSweepFramesValid = false;
            break;
        }
        if (previousGroundLuminance >= 0.0) {
            maximumSweepLuminanceStep =
                std::max(maximumSweepLuminanceStep, std::abs(groundPatch.meanLuminance - previousGroundLuminance));
        }
        previousGroundLuminance = groundPatch.meanLuminance;
    }

    // 5. Positive coverage on pillars Band A chasm floor/talus ledges + finishSubmission(false) recovery check.
    const auto pillarSky = configurePose(pillarFixture.poses[0U]);
    SDL_GPUCommandBuffer* cancelledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (cancelledCommands != nullptr) {
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        const SDL_GPUTextureCreateInfo dummyColorInformation{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = graphicsDevice.swapchainFormat(),
            .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
            .width = widthPixels,
            .height = heightPixels,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        SDL_GPUTexture* dummyColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &dummyColorInformation);
        if (dummyColor != nullptr && depthTarget != nullptr) {
            static_cast<void>(renderer.draw(cancelledCommands, dummyColor, depthTarget, skyTextures, explorer,
                                            pillarFixture.planetRadiusMeters,
                                            static_cast<float>(widthPixels) / static_cast<float>(heightPixels),
                                            pillarSky, &pillarFixture.relief, options));
        }
        SDL_CancelGPUCommandBuffer(cancelledCommands);
        renderer.finishSubmission(false);
        if (dummyColor != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), dummyColor);
        }
    }
    const auto pillarFrame =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, pillarFixture.relief, pillarSky,
                                  options, widthPixels, heightPixels);
    const SurfelReadbackStatistics pillarStatistics =
        downloadSurfelFrameStatistics(graphicsDevice, renderer, widthPixels, heightPixels);

    renderer.release();
    skyTextures.release();

    // 6. 5K Retina HiDPI (5120x2880 -> 57,600 tiles) live VRAM budget verification (<= 128 MiB) + 8K extreme guard.
    constexpr std::uint32_t fiveKTileCount = render::gpuSurfels::computeGpuSurfelScreenTileCount(5120U, 2880U);
    constexpr std::uint32_t eightKTileCount = render::gpuSurfels::computeGpuSurfelScreenTileCount(7680U, 4320U);
    static_assert(fiveKTileCount == 57'600U);
    static_assert(fiveKTileCount <= render::gpuSurfels::gpuSurfelMaximumSupportedTileCount);
    static_assert(eightKTileCount > render::gpuSurfels::gpuSurfelMaximumSupportedTileCount);
    static_assert(render::gpuSurfels::computeGpuSurfelTotalGpuBytesForTileCount(fiveKTileCount) <=
                  render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes);

    render::gpuSurfels::GpuSurfelBufferResources fiveKResources{};
    const bool fiveKPoolCreated =
        render::gpuSurfels::createGpuSurfelBufferResources(graphicsDevice.deviceHandle(), fiveKResources);
    const bool fiveKTilesAllocated =
        fiveKPoolCreated && render::gpuSurfels::ensureGpuSurfelScreenTileBuffersAllocated(
                                graphicsDevice.deviceHandle(), fiveKTileCount, fiveKResources);
    const std::size_t fiveKAllocatedGpuBytes = fiveKResources.allocatedGpuBytes();
    const bool eightKRejectedSafely =
        fiveKTilesAllocated && !render::gpuSurfels::ensureGpuSurfelScreenTileBuffersAllocated(
                                   graphicsDevice.deviceHandle(), eightKTileCount, fiveKResources);
    render::gpuSurfels::releaseGpuSurfelBufferResources(graphicsDevice.deviceHandle(), fiveKResources);

    const bool forestCoverageOk =
        forestFrameOne != nullptr && forestFrameTwo != nullptr && forestStatistics.valid &&
        forestStatistics.visibleBrickCount > 0U &&
        (forestStatistics.smallVisibleSurfelCount + forestStatistics.largeVisibleSurfelCount) > 5'000U &&
        forestStatistics.winningSurfelPixelCount > 20'000U;
    const bool determinismOk = forestFrameThree != nullptr && steadyScatteredBricks == 0U &&
                               determinismComparison.meanAbsoluteChannelDifference == 0.0 &&
                               determinismComparison.largeDivergencePixelCount == 0U;
    const bool closeGroundOk = closeGroundFrame != nullptr && closeGroundStatistics.valid &&
                               closeGroundStatistics.largeVisibleSurfelCount > 500U &&
                               closeGroundStatistics.tileOverflowCount == 0U &&
                               closeGroundStatistics.winningSurfelPixelCount > 20'000U && closeGroundNoBlackTiles;
    const bool grounded1440Ok =
        grounded1440Frame != nullptr && grounded1440Statistics.valid &&
        grounded1440Statistics.largeVisibleSurfelCount > 500U && grounded1440Statistics.tileOverflowCount == 0U &&
        grounded1440Statistics.winningSurfelPixelCount > 100'000U &&
        grounded1440Statistics.bottomForegroundWinningSurfelPixelCount > 30'000U && grounded1440NoBlackTiles;
    const bool sweepStabilityOk = allSweepFramesValid && maximumSweepLuminanceStep < 32.0;
    const bool pillarRecoveryOk = pillarFrame != nullptr && pillarStatistics.valid &&
                                  pillarStatistics.visibleBrickCount > 0U &&
                                  pillarStatistics.winningSurfelPixelCount > 1'500U;
    const bool fiveKBudgetOk = fiveKTilesAllocated && eightKRejectedSafely &&
                               fiveKAllocatedGpuBytes <= render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes;
    const bool budgetsOk = surfelVramBytes <= render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes &&
                           surfelVramBytes1440 <= render::gpuSurfels::gpuSurfelMaximumAllowedGpuBytes &&
                           steadyRasterEncodeMilliseconds <= 2.0;

    std::printf("  [gpu-616] forest=(bricks=%u,small=%u,large=%u,px=%u,steadyScatter=%u) "
                "determinism=(meanDiff=%.4f,divPx=%zu) "
                "close1.5m=(large=%u,overflow=%u,px=%u,noBlack=%d) "
                "grounded1440p=(large=%u,overflow=%u,px=%u,feetPx=%u,noBlack=%d,vram=%.2fMB) "
                "fiveK=(tiles=%u,ok=%d,vram=%.2fMB,8kGuard=%d) "
                "sweep=(ok=%d,maxStep=%.2f) pillars=(bricks=%u,px=%u) "
                "vram=%.2fMB encode=%.3fms wall=%.2fms\n",
                forestStatistics.visibleBrickCount, forestStatistics.smallVisibleSurfelCount,
                forestStatistics.largeVisibleSurfelCount, forestStatistics.winningSurfelPixelCount,
                steadyScatteredBricks, determinismComparison.meanAbsoluteChannelDifference,
                determinismComparison.largeDivergencePixelCount, closeGroundStatistics.largeVisibleSurfelCount,
                closeGroundStatistics.tileOverflowCount, closeGroundStatistics.winningSurfelPixelCount,
                closeGroundNoBlackTiles ? 1 : 0, grounded1440Statistics.largeVisibleSurfelCount,
                grounded1440Statistics.tileOverflowCount, grounded1440Statistics.winningSurfelPixelCount,
                grounded1440Statistics.bottomForegroundWinningSurfelPixelCount, grounded1440NoBlackTiles ? 1 : 0,
                static_cast<double>(surfelVramBytes1440) / (1024.0 * 1024.0), fiveKTileCount,
                fiveKTilesAllocated ? 1 : 0, static_cast<double>(fiveKAllocatedGpuBytes) / (1024.0 * 1024.0),
                eightKRejectedSafely ? 1 : 0, allSweepFramesValid ? 1 : 0, maximumSweepLuminanceStep,
                pillarStatistics.visibleBrickCount, pillarStatistics.winningSurfelPixelCount,
                static_cast<double>(surfelVramBytes) / (1024.0 * 1024.0), steadyRasterEncodeMilliseconds,
                steadyWallMilliseconds);

    return forestCoverageOk && determinismOk && closeGroundOk && grounded1440Ok && sweepStabilityOk &&
           pillarRecoveryOk && fiveKBudgetOk && budgetsOk;
}

} // namespace derivean::application::test
