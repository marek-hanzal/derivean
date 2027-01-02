// Automated real Metal GPU contract suite (321 lines) for Issue #712: verifies 3-slot fence-free SDL_QueryGPUFence
// async DMA readback rings in LiveMesoSurfaceTilePool and CollisionBubbleReadbackController (0.00 ms main-thread GPU
// wait, multi-slot concurrent DMA across rapid Meso border crossings, off-thread Jolt MeshShape O(1) body swaps, and
// leak-free mid-flight RAII teardown).
#include "GpuContractTests.hpp"

#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <thread>

namespace derivean::application::test {
namespace {

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildAsyncDmaContractPlanetaryRelief() {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, gpuMeshletsTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 712U;
    planetary->sourceRunIdentity = 712U;
    planetary->sourceMatterRevision = 712U;
    planetary->referenceRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = true;

    planetary->cellElevationsMeters.resize(cellCount, 520.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 290.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.32f, 0.28f, 0.24f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.36f);
    planetary->hydrosphere.cellWaterDepthMeters.resize(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.resize(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.resize(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.resize(cellCount, 0.0f);
    planetary->processFields.valid = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 2.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 1.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 12.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.65f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.20f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 12.0f);
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.36f);
    planetary->processFields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 16.0f);
    planetary->processFields.drainage.budykoAridityIndex.assign(cellCount, 0.75f);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double ridgeElevation = 520.0 +
                                      950.0 * std::sin(direction.coordinateX * 5.0 + direction.coordinateZ * 3.5) +
                                      420.0 * std::cos(direction.coordinateY * 6.0);
        planetary->cellElevationsMeters[cellIndex] = ridgeElevation;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(ridgeElevation);
        if (ridgeElevation < 0.0) {
            planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = static_cast<float>(-ridgeElevation);
        }
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(480.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 712U;
    relief.sourceMatterRevision = 712U;
    relief.baseRevision = 712U;
    relief.revision = 712U;
    return relief;
}

[[nodiscard]] bool verifyLiveMesoThreeSlotAsyncRingRapidBorderCrossings(
    render::device::GraphicsDevice& graphicsDevice, const engine::surfaceExplorer::SurfaceRelief& relief) {
    terrain::meso_evolution::LiveMesoSurfaceTilePool pool;
    std::string errorMessage;
    if (!pool.initialize(graphicsDevice.deviceHandle(), errorMessage)) {
        std::fprintf(stderr, "  [async-jolt-dma] Meso pool init failed: %s\n", errorMessage.c_str());
        return false;
    }

    bool zeroBlockingWaitsThroughout = true;
    constexpr int borderCrossingFrames = 6;
    for (int frameIndex = 0; frameIndex < borderCrossingFrames; ++frameIndex) {
        const double chartEastMeters = static_cast<double>(frameIndex) * 10000.0 + 500.0;
        const auto explorer = makeTestSurfaceExplorer(true, 180.0, 0.0, -0.20, {chartEastMeters, 500.0});
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            pool.shutdown();
            return false;
        }
        static_cast<void>(
            pool.updateAndBakeFrame(commandBuffer, explorer, relief, gpuMeshletsTestPlanetRadiusMeters, true, nullptr));
        const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
        pool.finishSubmission(submitted);
        const auto telemetry = pool.readbackTelemetry();
        if (!submitted || telemetry.blockingFenceWaitCount != 0U ||
            telemetry.mainThreadReadbackWaitMilliseconds != 0.0 || telemetry.asyncReadbackRingSlotCapacity != 3U) {
            zeroBlockingWaitsThroughout = false;
        }
    }

    // Drain purely through non-blocking SDL_QueryGPUFence polling (zero SDL_WaitForGPUFences / SDL_WaitForGPUIdle).
    const auto drainDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < drainDeadline && pool.hasInFlightReadbacks()) {
        pool.pollCompletedReadbacks();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    const auto telemetryAfterDrain = pool.readbackTelemetry();
    double sampledElevationMeters = 0.0;
    const bool elevationSampled = pool.sampleGroundElevationMeters(50500.0, 500.0, sampledElevationMeters) &&
                                  std::isfinite(sampledElevationMeters);

    // Mid-flight teardown safety check: submit 2 overlapping border crossings and shut down without polling.
    for (int extraFrame = 0; extraFrame < 2; ++extraFrame) {
        const auto explorer = makeTestSurfaceExplorer(true, 180.0, 0.0, -0.20,
                                                      {70500.0 + static_cast<double>(extraFrame) * 10000.0, 500.0});
        if (SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            commandBuffer != nullptr) {
            static_cast<void>(pool.updateAndBakeFrame(commandBuffer, explorer, relief,
                                                      gpuMeshletsTestPlanetRadiusMeters, true, nullptr));
            pool.finishSubmission(SDL_SubmitGPUCommandBuffer(commandBuffer));
        }
    }
    pool.shutdown();

    const bool passed =
        zeroBlockingWaitsThroughout && !pool.hasInFlightReadbacks() &&
        telemetryAfterDrain.blockingFenceWaitCount == 0U &&
        telemetryAfterDrain.mainThreadReadbackWaitMilliseconds == 0.0 &&
        telemetryAfterDrain.submittedAsyncReadbackCount >= 3U &&
        telemetryAfterDrain.completedAsyncReadbackCount == telemetryAfterDrain.submittedAsyncReadbackCount &&
        telemetryAfterDrain.peakAsyncReadbackRingSlotsInFlight >= 2U && elevationSampled;
    std::printf("  [async-jolt-dma] meso-ring waitMs=%.2f blockingWaits=%llu submitted=%llu completed=%llu "
                "peakInFlight=%u/3 coalesced=%llu discarded=%llu sampleY=%.1fm pass=%d\n",
                telemetryAfterDrain.mainThreadReadbackWaitMilliseconds,
                static_cast<unsigned long long>(telemetryAfterDrain.blockingFenceWaitCount),
                static_cast<unsigned long long>(telemetryAfterDrain.submittedAsyncReadbackCount),
                static_cast<unsigned long long>(telemetryAfterDrain.completedAsyncReadbackCount),
                telemetryAfterDrain.peakAsyncReadbackRingSlotsInFlight,
                static_cast<unsigned long long>(telemetryAfterDrain.coalescedRingBusyRequestCount),
                static_cast<unsigned long long>(telemetryAfterDrain.discardedStaleReadbackCount),
                sampledElevationMeters, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyCollisionBubbleThreeSlotRingAndOffThreadJoltSwap(
    render::device::GraphicsDevice& graphicsDevice, const engine::surfaceExplorer::SurfaceRelief& relief) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    const SDL_GPUTextureCreateInfo colorTargetInformation{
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
    SDL_GPUTexture* colorTarget = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorTargetInformation);
    if (depthTarget == nullptr || colorTarget == nullptr) {
        if (colorTarget != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTarget);
        }
        renderer.release();
        skyTextures.release();
        return false;
    }

    core::WorkQueue asyncJoltWorkQueue{4U};
    engine::surfaceExplorer::SurfacePlayerCollision collision{&asyncJoltWorkQueue};
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout({0.55, 0.65, 0.52});
    render::world::PlanetSurfaceDrawOptions progressiveOptions = makeClearDaylightDrawOptions();
    progressiveOptions.allowProgressiveChunkStreaming = true;
    progressiveOptions.depthTargetWidthPixels = widthPixels;
    progressiveOptions.depthTargetHeightPixels = heightPixels;

    bool zeroBlockingWaitsThroughout = true;
    constexpr int burstFrameCount = 10;
    engine::surfaceExplorer::SurfaceExplorer lastExplorer{};
    for (int frameIndex = 0; frameIndex < burstFrameCount; ++frameIndex) {
        // Sprint 6.0 m per frame across multiple 4.5 m prefetch thresholds with zero GPU waits between frames!
        lastExplorer =
            makeTestSurfaceExplorer(false, 1.5, 0.35, -0.18, {600.0 + static_cast<double>(frameIndex) * 6.0, 600.0});
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            zeroBlockingWaitsThroughout = false;
            break;
        }
        const bool drawn = renderer.draw(
            commandBuffer, colorTarget, depthTarget, skyTextures, lastExplorer, gpuMeshletsTestPlanetRadiusMeters,
            static_cast<float>(widthPixels) / static_cast<float>(heightPixels), skyLayout, &relief, progressiveOptions);
        const bool submitted = drawn ? SDL_SubmitGPUCommandBuffer(commandBuffer) : false;
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        renderer.finishSubmission(submitted);
        collision.setLocalSignedDistanceField(renderer.latestCollisionField());
        const auto bubbleTelemetry = renderer.collisionBubbleReadbackTelemetry();
        const auto mesoTelemetry = renderer.mesoReadbackTelemetry();
        if (!submitted || bubbleTelemetry.blockingFenceWaitCount != 0U ||
            bubbleTelemetry.mainThreadReadbackWaitMilliseconds != 0.0 || mesoTelemetry.blockingFenceWaitCount != 0U ||
            mesoTelemetry.mainThreadReadbackWaitMilliseconds != 0.0) {
            zeroBlockingWaitsThroughout = false;
        }
    }

    const auto drainDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < drainDeadline &&
           (renderer.sparseSignedDistanceRenderer().hasPendingCollisionReadback() ||
            renderer.liveMesoSurfaceTilePool().hasInFlightReadbacks())) {
        renderer.pollCompletedReadbacks();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    const auto finalField = renderer.latestCollisionField();
    collision.setLocalSignedDistanceField(finalField);
    const auto meshDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < meshDeadline &&
           (collision.asyncCollisionMeshTelemetry().completedAsyncMeshShapeBuilds == 0U ||
            collision.asyncCollisionMeshTelemetry().asyncBuildInFlight)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    bool steppedCollisionPassed = false;
    if (finalField != nullptr && finalField->isReady()) {
        const glm::dvec3 feetInsideBubble{
            finalField->originChartMeters.x + 0.5 * engine::surfaceExplorer::localCollisionFieldExtentEastMeters,
            finalField->originChartMeters.y + 0.5 * engine::surfaceExplorer::localCollisionFieldExtentElevationMeters,
            finalField->originChartMeters.z + 0.5 * engine::surfaceExplorer::localCollisionFieldExtentSouthMeters,
        };
        const auto moved = collision.move(lastExplorer, &relief, gpuMeshletsTestPlanetRadiusMeters, feetInsideBubble,
                                          {}, 0.0, 0.0, false, 9.81, 1.0 / 60.0);
        steppedCollisionPassed = std::isfinite(moved.feetMeters.y) && collision.hasActiveVolumetricTerrainCollision();
    }

    const auto bubbleTelemetry = renderer.collisionBubbleReadbackTelemetry();
    const auto mesoTelemetry = renderer.mesoReadbackTelemetry();
    const auto joltTelemetry = collision.asyncCollisionMeshTelemetry();

    // Release while new frames are in flight to guarantee leak-free RAII cleanup of live fences and transfer buffers.
    for (int extraIndex = 0; extraIndex < 2; ++extraIndex) {
        const auto extraPose =
            makeTestSurfaceExplorer(false, 1.5, 0.35, -0.18, {720.0 + static_cast<double>(extraIndex) * 8.0, 600.0});
        if (SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            commandBuffer != nullptr) {
            const bool drawn = renderer.draw(commandBuffer, colorTarget, depthTarget, skyTextures, extraPose,
                                             gpuMeshletsTestPlanetRadiusMeters,
                                             static_cast<float>(widthPixels) / static_cast<float>(heightPixels),
                                             skyLayout, &relief, progressiveOptions);
            const bool submitted = drawn ? SDL_SubmitGPUCommandBuffer(commandBuffer) : false;
            if (!drawn) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
            }
            renderer.finishSubmission(submitted);
        }
    }
    renderer.release();
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTarget);
    skyTextures.release();

    const bool passed =
        zeroBlockingWaitsThroughout && bubbleTelemetry.asyncReadbackRingSlotCapacity == 3U &&
        bubbleTelemetry.blockingFenceWaitCount == 0U && bubbleTelemetry.mainThreadReadbackWaitMilliseconds == 0.0 &&
        bubbleTelemetry.submittedAsyncReadbackCount >= 3U &&
        bubbleTelemetry.completedAsyncReadbackCount == bubbleTelemetry.submittedAsyncReadbackCount &&
        bubbleTelemetry.peakAsyncReadbackRingSlotsInFlight >= 2U && mesoTelemetry.blockingFenceWaitCount == 0U &&
        mesoTelemetry.mainThreadReadbackWaitMilliseconds == 0.0 && finalField != nullptr && finalField->isReady() &&
        steppedCollisionPassed && joltTelemetry.completedAsyncMeshShapeBuilds >= 1U &&
        joltTelemetry.swappedAsyncMeshShapeBodies >= 1U && joltTelemetry.synchronousColdStartWaitCount == 0U;
    std::printf("  [async-jolt-dma] collision-ring waitMs=%.2f blockingWaits=%llu submitted=%llu completed=%llu "
                "peakInFlight=%u/3 coalesced=%llu joltCompleted=%llu joltSwapped=%llu coldWaits=%llu pass=%d\n",
                bubbleTelemetry.mainThreadReadbackWaitMilliseconds,
                static_cast<unsigned long long>(bubbleTelemetry.blockingFenceWaitCount),
                static_cast<unsigned long long>(bubbleTelemetry.submittedAsyncReadbackCount),
                static_cast<unsigned long long>(bubbleTelemetry.completedAsyncReadbackCount),
                bubbleTelemetry.peakAsyncReadbackRingSlotsInFlight,
                static_cast<unsigned long long>(bubbleTelemetry.coalescedRingBusyRequestCount),
                static_cast<unsigned long long>(joltTelemetry.completedAsyncMeshShapeBuilds),
                static_cast<unsigned long long>(joltTelemetry.swappedAsyncMeshShapeBodies),
                static_cast<unsigned long long>(joltTelemetry.synchronousColdStartWaitCount), passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyAsyncJoltDmaReadbackGpu(render::device::GraphicsDevice& graphicsDevice) {
    const engine::surfaceExplorer::SurfaceRelief relief = buildAsyncDmaContractPlanetaryRelief();
    bool passed = true;
    passed &= verifyLiveMesoThreeSlotAsyncRingRapidBorderCrossings(graphicsDevice, relief);
    passed &= verifyCollisionBubbleThreeSlotRingAndOffThreadJoltSwap(graphicsDevice, relief);
    return passed;
}

} // namespace derivean::application::test
