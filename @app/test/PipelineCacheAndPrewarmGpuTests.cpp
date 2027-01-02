// Cohesive GPU contract verification for persistent binary pipeline caching, concurrent generation-tracked disk flush,
// background WorkQueue pre-warming, prewarmed live meso-evolution compute cache reuse, corrupt-cache self-healing,
// zero-stutter first surface frame, and mid-prewarm cancellation safety (557 lines).
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/CreateEmbeddedShaders.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "pipeline-cache/constant/PipelineCacheConstants.hpp"
#include "pipeline-cache/fn/BinaryPipelineCacheSerialization.hpp"
#include "pipeline-cache/fn/PipelineCacheHashing.hpp"
#include "pipeline-cache/service/PipelinePrewarmScheduler.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <optional>
#include <string>
#include <system_error>
#include <thread>
#include <unordered_set>
#include <vector>

namespace derivean::application::test {
namespace {

class ScopedTemporaryDirectory final {
  public:
    explicit ScopedTemporaryDirectory(std::string_view label) {
        const auto timestampToken =
            static_cast<unsigned long long>(std::chrono::steady_clock::now().time_since_epoch().count());
        directoryPath_ = std::filesystem::temp_directory_path() /
                         ("derivean-" + std::string(label) + "-" + std::to_string(timestampToken));
        std::error_code createError;
        std::filesystem::create_directories(directoryPath_, createError);
    }

    ~ScopedTemporaryDirectory() {
        std::error_code removeError;
        std::filesystem::remove_all(directoryPath_, removeError);
    }

    ScopedTemporaryDirectory(const ScopedTemporaryDirectory&) = delete;
    ScopedTemporaryDirectory& operator=(const ScopedTemporaryDirectory&) = delete;

    [[nodiscard]] const std::filesystem::path& path() const noexcept {
        return directoryPath_;
    }

  private:
    std::filesystem::path directoryPath_;
};

[[nodiscard]] bool verifyColdAndWarmPrewarmAndZeroStutterFirstSurfaceFrame(
    const std::filesystem::path& cacheDirectory) {
    using namespace render::pipelineCache;
    const BinaryPipelineCacheConfiguration cacheConfiguration{
        .cacheDirectoryOverride = cacheDirectory,
        .enableDiskPersistence = true,
    };

    // 1. Cold pre-warm: builds every registered pipeline across core::WorkQueue and writes disk cache atomically.
    PipelineCacheTelemetry coldTelemetry{};
    std::filesystem::path persistedCacheFilePath;
    {
        render::device::GraphicsDevice coldDevice;
        if (!coldDevice.initialize(nullptr, false, cacheConfiguration)) {
            std::fprintf(stderr, "[pipeline-cache-test] Cold GraphicsDevice initialization failed.\n");
            return false;
        }
        persistedCacheFilePath = coldDevice.binaryPipelineCache().cacheFilePath();
        const PipelineCacheTelemetry initialColdTelemetry = coldDevice.pipelineCacheTelemetry();
        if (initialColdTelemetry.diskLoadStatus != BinaryPipelineCacheLoadStatus::MissingColdStart ||
            initialColdTelemetry.loadedDiskEntryCount != 0U) {
            std::fprintf(stderr, "[pipeline-cache-test] Expected MissingColdStart on fresh temp directory.\n");
            return false;
        }

        PipelinePrewarmScheduler coldScheduler;
        if (!coldScheduler.start(coldDevice)) {
            std::fprintf(stderr, "[pipeline-cache-test] Failed to start cold PipelinePrewarmScheduler.\n");
            return false;
        }
        coldScheduler.waitUntilComplete();
        coldTelemetry = coldScheduler.snapshotTelemetry(coldDevice);
        coldDevice.shutdown();
    }

    if (!coldTelemetry.prewarmCompleted || coldTelemetry.prewarmCancelled ||
        coldTelemetry.prewarmTotalPipelineCount < 80U ||
        coldTelemetry.prewarmCompletedPipelineCount != coldTelemetry.prewarmTotalPipelineCount ||
        coldTelemetry.prewarmFailedPipelineCount != 0U || coldTelemetry.binaryCacheHitCount != 0U ||
        coldTelemetry.binaryCacheMissCount == 0U || coldTelemetry.persistedDiskEntryCount == 0U) {
        std::fprintf(stderr,
                     "[pipeline-cache-test] Cold pre-warm check failed: total=%u completed=%u failed=%u "
                     "hits=%llu misses=%llu persisted=%u\n",
                     coldTelemetry.prewarmTotalPipelineCount, coldTelemetry.prewarmCompletedPipelineCount,
                     coldTelemetry.prewarmFailedPipelineCount,
                     static_cast<unsigned long long>(coldTelemetry.binaryCacheHitCount),
                     static_cast<unsigned long long>(coldTelemetry.binaryCacheMissCount),
                     coldTelemetry.persistedDiskEntryCount);
        return false;
    }

    std::error_code fileStatusError;
    if (!std::filesystem::exists(persistedCacheFilePath, fileStatusError) || fileStatusError ||
        std::filesystem::file_size(persistedCacheFilePath, fileStatusError) < binaryPipelineCacheHeaderByteCount) {
        std::fprintf(stderr, "[pipeline-cache-test] Persisted cache file missing or empty.\n");
        return false;
    }

    // 2. Warm restart: loads persistent cache cleanly and verifies 100% persistent binary hits across pre-warm.
    render::device::GraphicsDevice warmDevice;
    if (!warmDevice.initialize(nullptr, false, cacheConfiguration)) {
        std::fprintf(stderr, "[pipeline-cache-test] Warm GraphicsDevice initialization failed.\n");
        return false;
    }
    const PipelineCacheTelemetry initialWarmTelemetry = warmDevice.pipelineCacheTelemetry();
    if (initialWarmTelemetry.diskLoadStatus != BinaryPipelineCacheLoadStatus::LoadedValid ||
        initialWarmTelemetry.corruptCacheRecovered ||
        initialWarmTelemetry.loadedDiskEntryCount != coldTelemetry.persistedDiskEntryCount) {
        std::fprintf(stderr, "[pipeline-cache-test] Warm cache load failed: status=%u loaded=%u expected=%u\n",
                     static_cast<unsigned>(initialWarmTelemetry.diskLoadStatus),
                     initialWarmTelemetry.loadedDiskEntryCount, coldTelemetry.persistedDiskEntryCount);
        warmDevice.shutdown();
        return false;
    }

    PipelinePrewarmScheduler warmScheduler;
    if (!warmScheduler.start(warmDevice)) {
        std::fprintf(stderr, "[pipeline-cache-test] Failed to start warm PipelinePrewarmScheduler.\n");
        warmDevice.shutdown();
        return false;
    }
    warmScheduler.waitUntilComplete();
    const PipelineCacheTelemetry warmTelemetry = warmScheduler.snapshotTelemetry(warmDevice);
    if (!warmTelemetry.prewarmCompleted || warmTelemetry.prewarmFailedPipelineCount != 0U ||
        warmTelemetry.prewarmCompletedPipelineCount != warmTelemetry.prewarmTotalPipelineCount ||
        warmTelemetry.binaryCacheHitCount != coldTelemetry.binaryCacheMissCount ||
        warmTelemetry.binaryCacheMissCount != 0U) {
        std::fprintf(stderr,
                     "[pipeline-cache-test] Warm pre-warm check failed: hits=%llu misses=%llu expectedHits=%llu\n",
                     static_cast<unsigned long long>(warmTelemetry.binaryCacheHitCount),
                     static_cast<unsigned long long>(warmTelemetry.binaryCacheMissCount),
                     static_cast<unsigned long long>(coldTelemetry.binaryCacheMissCount));
        warmDevice.shutdown();
        return false;
    }

    // 3. First 3D surface frame after pre-warming must incur 0 new pipeline compilations (0.00 ms stutter).
    bool firstSurfaceZeroStutterPassed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(warmDevice, 640, 360, 1.0f, false, false)) {
            warmDevice.shutdown();
            return false;
        }
        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        const engine::planetRun::Configuration configuration = makeFastSandboxTestConfiguration(2U);
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            warmDevice.shutdown();
            return false;
        }
        const auto preparedOrbital = scene.planet.prepare();
        std::optional<core::Vector3Double> sunlitSite;
        if (preparedOrbital) {
            const auto sunDirection = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            sunlitSite = core::Vector3Double{sunDirection.x, sunDirection.y, sunDirection.z};
        }
        if (!scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value()) {
            scene.releaseRenderResources();
            warmDevice.shutdown();
            return false;
        }

        const PipelineCompilationSnapshot beforeSurfaceFrame = warmDevice.pipelineCompilationSnapshot();
        PresentedFrame frame;
        const DesktopFrameResult drawResult = drawDesktop(warmDevice, desktop, &frame, &scene);
        const PipelineCompilationSnapshot afterSurfaceFrame = warmDevice.pipelineCompilationSnapshot();
        const PipelineCacheTelemetry postSurfaceTelemetry = warmDevice.pipelineCacheTelemetry();

        const std::uint64_t newCompilationsDuringSurfaceFrame =
            afterSurfaceFrame.totalCompiledPipelineCount - beforeSurfaceFrame.totalCompiledPipelineCount;
        const std::uint64_t inMemoryHitsDuringSurfaceFrame =
            afterSurfaceFrame.inMemoryPipelineHitCount - beforeSurfaceFrame.inMemoryPipelineHitCount;

        std::printf("[pipeline-cache-test] coldPrewarm=%.2fms (%u pipelines, %u persisted) "
                    "warmPrewarm=%.2fms (hits=%llu misses=%llu) "
                    "firstSurfaceNewCompiles=%llu firstSurfaceStutter=%.3fms inMemoryHits=%llu\n",
                    coldTelemetry.prewarmElapsedMilliseconds, coldTelemetry.prewarmTotalPipelineCount,
                    coldTelemetry.persistedDiskEntryCount, warmTelemetry.prewarmElapsedMilliseconds,
                    static_cast<unsigned long long>(warmTelemetry.binaryCacheHitCount),
                    static_cast<unsigned long long>(warmTelemetry.binaryCacheMissCount),
                    static_cast<unsigned long long>(newCompilationsDuringSurfaceFrame),
                    postSurfaceTelemetry.firstSurfaceFrameCompileStutterMilliseconds,
                    static_cast<unsigned long long>(inMemoryHitsDuringSurfaceFrame));

        firstSurfaceZeroStutterPassed = (drawResult == DesktopFrameResult::Complete) &&
                                        (newCompilationsDuringSurfaceFrame == 0U) &&
                                        postSurfaceTelemetry.firstSurfaceFrameMeasured &&
                                        (postSurfaceTelemetry.firstSurfaceFrameCompiledPipelineCount == 0U) &&
                                        (postSurfaceTelemetry.firstSurfaceFrameCompileStutterMilliseconds == 0.0) &&
                                        (inMemoryHitsDuringSurfaceFrame > 0U);

        // 3b. Verify all 8 live meso-evolution compute shaders hit warmDevice's prewarmed cache without creating
        // duplicate pipelines or releasing GraphicsDevice-owned pipelines during pool shutdown.
        bool liveMesoPrewarmCacheHitsPassed = false;
        bool enteredDrySite = false;
        const auto planetSnapshot = scene.planet.read().snapshot;
        const auto* planetColumns = planetSnapshot != nullptr ? planetSnapshot->columns() : nullptr;
        if (planetColumns != nullptr && planetColumns->grid != nullptr && planetColumns->columnCount() > 0U) {
            std::uint32_t highestDryColumn = 0U;
            double highestDryElevationMeters = -1.0e9;
            for (std::uint32_t columnIndex = 0U; columnIndex < planetColumns->columnCount(); ++columnIndex) {
                const double waterMass = columnIndex < planetColumns->waterMassKilograms.size()
                                             ? planetColumns->waterMassKilograms[columnIndex]
                                             : 0.0;
                const double elevation = planetColumns->elevationMeters[columnIndex];
                if (waterMass <= 0.0 && elevation > highestDryElevationMeters) {
                    highestDryElevationMeters = elevation;
                    highestDryColumn = columnIndex;
                }
            }
            const auto dryDirection = planetColumns->grid->cellDirections[highestDryColumn];
            enteredDrySite =
                scene.planet
                    .enterLocalSurface(core::Vector3Double{dryDirection.coordinateX, dryDirection.coordinateY,
                                                           dryDirection.coordinateZ},
                                       true, 120.0, 0.45, -0.20)
                    .has_value();
        }
        const auto relief = scene.planet.surfaceState().relief;
        const auto explorer = scene.planet.surfaceState().explorer;
        if (enteredDrySite && relief != nullptr && relief->planetaryCells != nullptr) {
            const double planetRadiusMeters = std::max(relief->planetaryCells->referenceRadiusMeters, 1.0);
            const auto acquireCachedTerrainThunk =
                [](void* context, const terrain::EmbeddedComputePipelineSpecification& specification) noexcept
                -> SDL_GPUComputePipeline* {
                if (context == nullptr) {
                    return nullptr;
                }
                try {
                    return static_cast<const render::device::GraphicsDevice*>(context)
                        ->acquireCachedTerrainComputePipeline(specification);
                } catch (...) {
                    return nullptr;
                }
            };

            const auto bakeOnceWithCachedPool = [&](std::uint64_t& newCompilationsOut,
                                                    std::uint64_t& inMemoryHitsOut) -> bool {
                const PipelineCompilationSnapshot beforePool = warmDevice.pipelineCompilationSnapshot();
                terrain::meso_evolution::LiveMesoSurfaceTilePool pool;
                std::string errorMessage;
                if (!pool.initialize(warmDevice.deviceHandle(), errorMessage, acquireCachedTerrainThunk,
                                     static_cast<void*>(&warmDevice))) {
                    return false;
                }
                SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(warmDevice.deviceHandle());
                if (commandBuffer == nullptr) {
                    pool.shutdown();
                    return false;
                }
                const auto bakeResult =
                    pool.updateAndBakeFrame(commandBuffer, explorer, *relief, planetRadiusMeters, false, nullptr);
                SDL_GPUFence* const fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
                pool.finishSubmission(fence != nullptr);
                if (fence != nullptr) {
                    SDL_WaitForGPUFences(warmDevice.deviceHandle(), true, &fence, 1U);
                    SDL_ReleaseGPUFence(warmDevice.deviceHandle(), fence);
                }
                const PipelineCompilationSnapshot afterPool = warmDevice.pipelineCompilationSnapshot();
                newCompilationsOut = afterPool.totalCompiledPipelineCount - beforePool.totalCompiledPipelineCount;
                inMemoryHitsOut = afterPool.inMemoryPipelineHitCount - beforePool.inMemoryPipelineHitCount;
                pool.shutdown();
                return fence != nullptr && bakeResult.active;
            };

            std::uint64_t firstPoolCompilations = 999U;
            std::uint64_t firstPoolHits = 0U;
            std::uint64_t secondPoolCompilations = 999U;
            std::uint64_t secondPoolHits = 0U;
            const bool firstBaked = bakeOnceWithCachedPool(firstPoolCompilations, firstPoolHits);
            const bool secondBaked = firstBaked && bakeOnceWithCachedPool(secondPoolCompilations, secondPoolHits);
            liveMesoPrewarmCacheHitsPassed = firstBaked && secondBaked && firstPoolCompilations == 0U &&
                                             firstPoolHits == 8U && secondPoolCompilations == 0U &&
                                             secondPoolHits == 8U;
            std::printf("[pipeline-cache-test] liveMesoPrewarmHits first=(compiles=%llu hits=%llu) "
                        "second=(compiles=%llu hits=%llu) pass=%d\n",
                        static_cast<unsigned long long>(firstPoolCompilations),
                        static_cast<unsigned long long>(firstPoolHits),
                        static_cast<unsigned long long>(secondPoolCompilations),
                        static_cast<unsigned long long>(secondPoolHits), liveMesoPrewarmCacheHitsPassed ? 1 : 0);
        }
        firstSurfaceZeroStutterPassed &= liveMesoPrewarmCacheHitsPassed;
        scene.releaseRenderResources();
    }
    warmDevice.shutdown();
    return firstSurfaceZeroStutterPassed;
}

[[nodiscard]] bool verifyCorruptAndEnvironmentInvalidationSelfHealing(const std::filesystem::path& cacheDirectory) {
    using namespace render::pipelineCache;
    const BinaryPipelineCacheConfiguration cacheConfiguration{
        .cacheDirectoryOverride = cacheDirectory,
        .enableDiskPersistence = true,
    };
    const std::filesystem::path cacheFilePath = resolvePipelineCacheFilePath(cacheDirectory);

    // 4a. Truncated cache file recovers cleanly and heals on flush.
    const std::vector<std::uint8_t> truncatedBytes{'D', 'R', 'V', 'P', 'S', 'O', '0', '1', 1U, 0U, 0U, 0U, 0U};
    if (!engine::planetPersistence::writeFileAtomically(cacheFilePath, truncatedBytes)) {
        return false;
    }
    {
        render::device::GraphicsDevice recoveryDevice;
        if (!recoveryDevice.initialize(nullptr, false, cacheConfiguration)) {
            return false;
        }
        const PipelineCacheTelemetry recoveredTelemetry = recoveryDevice.pipelineCacheTelemetry();
        if (recoveredTelemetry.diskLoadStatus != BinaryPipelineCacheLoadStatus::CorruptRecovered ||
            !recoveredTelemetry.corruptCacheRecovered) {
            std::fprintf(stderr, "[pipeline-cache-test] Truncated cache did not trigger CorruptRecovered.\n");
            return false;
        }
        PipelinePrewarmScheduler healScheduler;
        if (!healScheduler.start(recoveryDevice)) {
            return false;
        }
        healScheduler.waitUntilComplete();
        recoveryDevice.shutdown();
    }

    // 4b. Single-bit payload flip triggers CRC-32 mismatch recovery without crashing.
    auto healedBytes =
        engine::planetPersistence::readEntireFileBounded(cacheFilePath, maximumBinaryPipelineCacheFileBytes);
    if (!healedBytes || healedBytes->size() <= binaryPipelineCacheHeaderByteCount + 16U) {
        std::fprintf(stderr, "[pipeline-cache-test] Healed cache file unreadable.\n");
        return false;
    }
    std::vector<std::uint8_t> bitFlippedBytes = *healedBytes;
    bitFlippedBytes[bitFlippedBytes.size() - 8U] ^= 0x40U;
    if (!engine::planetPersistence::writeFileAtomically(cacheFilePath, bitFlippedBytes)) {
        return false;
    }
    {
        render::device::GraphicsDevice checksumCheckDevice;
        if (!checksumCheckDevice.initialize(nullptr, false, cacheConfiguration)) {
            return false;
        }
        const PipelineCacheTelemetry checksumTelemetry = checksumCheckDevice.pipelineCacheTelemetry();
        const PipelineCacheEnvironmentFingerprint realFingerprint =
            checksumCheckDevice.binaryPipelineCache().environmentFingerprint();
        if (checksumTelemetry.diskLoadStatus != BinaryPipelineCacheLoadStatus::CorruptRecovered ||
            !checksumTelemetry.corruptCacheRecovered) {
            std::fprintf(stderr, "[pipeline-cache-test] Single-bit flip did not fail CRC-32 check.\n");
            return false;
        }

        // 4c. Driver/backend change invalidates stale entries cleanly without crashing.
        PipelineCacheEnvironmentFingerprint upgradedDriverFingerprint = realFingerprint;
        upgradedDriverFingerprint.driverVersion += ".999";
        upgradedDriverFingerprint.fingerprintHash64 = computeEnvironmentFingerprintHash64(upgradedDriverFingerprint);
        const DeserializedBinaryPipelineCache mismatchDecoded =
            deserializeBinaryPipelineCache(*healedBytes, upgradedDriverFingerprint);
        if (mismatchDecoded.status != BinaryPipelineCacheLoadStatus::EnvironmentMismatchRecovered ||
            !mismatchDecoded.entries.empty()) {
            std::fprintf(stderr, "[pipeline-cache-test] Driver version change did not invalidate cache.\n");
            return false;
        }

        // 4d. Single shader-byte change alters deterministic 64-bit binary cache key.
        const std::vector<std::uint8_t> shaderBytesA{0x4DU, 0x54U, 0x4CU, 0x42U, 0x10U, 0x20U};
        const std::vector<std::uint8_t> shaderBytesB{0x4DU, 0x54U, 0x4CU, 0x42U, 0x10U, 0x21U};
        const std::uint64_t keyA = computeBinaryPipelineCacheKey64(
            realFingerprint.fingerprintHash64, 0x1234ULL, computeByteSpanFowlerNollVo1a64(shaderBytesA), 0x5678ULL);
        const std::uint64_t keyB = computeBinaryPipelineCacheKey64(
            realFingerprint.fingerprintHash64, 0x1234ULL, computeByteSpanFowlerNollVo1a64(shaderBytesB), 0x5678ULL);
        if (keyA == keyB) {
            std::fprintf(stderr, "[pipeline-cache-test] Shader byte change produced colliding cache key.\n");
            return false;
        }
        checksumCheckDevice.shutdown();
    }
    return true;
}

[[nodiscard]] bool verifyMidPrewarmCancellationAndShutdownSafety(const std::filesystem::path& cacheDirectory) {
    using namespace render::pipelineCache;
    const BinaryPipelineCacheConfiguration cacheConfiguration{
        .cacheDirectoryOverride = cacheDirectory,
        .enableDiskPersistence = true,
    };

    for (std::uint32_t iteration = 0U; iteration < 3U; ++iteration) {
        render::device::GraphicsDevice transientDevice;
        if (!transientDevice.initialize(nullptr, false, cacheConfiguration)) {
            return false;
        }
        PipelinePrewarmScheduler scheduler;
        if (!scheduler.start(transientDevice)) {
            return false;
        }
        if (iteration == 1U) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        if (iteration == 2U) {
            // Exercise pre-shutdown hook directly: GraphicsDevice::shutdown must stop & join scheduler cleanly.
            transientDevice.shutdown();
        } else {
            scheduler.cancelAndWait();
            transientDevice.shutdown();
        }
        if (scheduler.isRunning()) {
            std::fprintf(stderr, "[pipeline-cache-test] Scheduler still running after cancellation.\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyConcurrentFlushPreservesDirtyGeneration(const std::filesystem::path& cacheDirectory) {
    using namespace render::pipelineCache;
    const BinaryPipelineCacheConfiguration cacheConfiguration{
        .cacheDirectoryOverride = cacheDirectory,
        .enableDiskPersistence = true,
    };

    BinaryPipelineCache cache;
    cache.initialize(nullptr, render::device::embeddedGpuShaderFormat, cacheConfiguration);
    const std::uint64_t environmentHash = cache.environmentFingerprint().fingerprintHash64;
    const auto makeRecord = [&](std::uint64_t identifierValue) noexcept {
        const std::uint64_t shaderHash = combinePipelineCacheHashes(0x9E3779B97F4A7C15ULL, identifierValue);
        const std::uint64_t layoutHash = combinePipelineCacheHashes(0xD6E8FEB86659FD93ULL, identifierValue);
        return BinaryPipelineCacheEntryRecord{
            .cacheKey64 = computeBinaryPipelineCacheKey64(environmentHash, identifierValue, shaderHash, layoutHash),
            .pipelineIdentifierHash64 = identifierValue,
            .shaderContentHash64 = shaderHash,
            .pipelineLayoutHash64 = layoutHash,
            .shaderBinaryByteCount = 4096ULL + identifierValue,
            .compiledDurationMicroseconds = 120ULL,
            .pipelineKind = static_cast<std::uint32_t>(CachedPipelineKind::RenderCompute),
            .colorTargetFormat = 0U,
            .warmVerificationCount = 1U,
        };
    };

    constexpr std::uint64_t initialRecordCount = 256ULL;
    std::uint64_t nextIdentifier = 1ULL;
    for (std::uint64_t index = 0ULL; index < initialRecordCount; ++index) {
        static_cast<void>(cache.recordCompiledPipeline(makeRecord(nextIdentifier++), 120'000ULL));
    }
    if (!cache.hasUnflushedMutations()) {
        std::fprintf(stderr, "[pipeline-cache-test] Expected unflushed mutations after seeding initial records.\n");
        return false;
    }

    // Repeatedly overlap recordCompiledPipeline() on a worker thread with flushToDisk()'s unlocked atomic file write.
    constexpr std::uint32_t raceIterationCount = 16U;
    std::uint64_t concurrentRecordsAddedTotal = 0ULL;
    bool observedRemainingDirtyAfterFlush = false;
    bool allFlushesSucceeded = true;
    for (std::uint32_t iteration = 0U; iteration < raceIterationCount; ++iteration) {
        // Ensure every iteration starts dirty so flushToDisk() always performs a real atomic write.
        static_cast<void>(cache.recordCompiledPipeline(makeRecord(nextIdentifier++), 120'000ULL));

        const std::uint64_t workerBaseIdentifier = 100'000ULL + static_cast<std::uint64_t>(iteration) * 10'000ULL;
        std::atomic<bool> flushStarted{false};
        std::atomic<bool> flushFinished{false};
        std::atomic<std::uint32_t> addedInIteration{0U};

        std::thread concurrentWriter([&] {
            while (!flushStarted.load(std::memory_order_acquire)) {
                std::this_thread::yield();
            }
            // Keep total inserted entries strictly below maximumBinaryPipelineCacheEntryCount (4096).
            constexpr std::uint32_t maximumIterationAdditions = 128U;
            std::uint32_t addedCount = 0U;
            while (!flushFinished.load(std::memory_order_acquire) && addedCount < maximumIterationAdditions) {
                static_cast<void>(
                    cache.recordCompiledPipeline(makeRecord(workerBaseIdentifier + addedCount), 120'000ULL));
                ++addedCount;
                std::this_thread::yield();
            }
            addedInIteration.store(addedCount, std::memory_order_release);
        });

        flushStarted.store(true, std::memory_order_release);
        const bool flushed = cache.flushToDisk();
        flushFinished.store(true, std::memory_order_release);
        concurrentWriter.join();

        allFlushesSucceeded &= flushed;
        concurrentRecordsAddedTotal += addedInIteration.load(std::memory_order_acquire);
        if (cache.hasUnflushedMutations()) {
            observedRemainingDirtyAfterFlush = true;
        }
    }

    const std::filesystem::path persistedFilePath = cache.cacheFilePath();
    cache.shutdownAndFlush();
    const bool cleanAfterShutdown = !cache.hasUnflushedMutations();

    const std::uint64_t expectedTotalRecords =
        initialRecordCount + static_cast<std::uint64_t>(raceIterationCount) + concurrentRecordsAddedTotal;
    const auto persistedBytes =
        engine::planetPersistence::readEntireFileBounded(persistedFilePath, maximumBinaryPipelineCacheFileBytes);
    bool reloadedComplete = false;
    std::size_t persistedEntryCount = 0U;
    if (persistedBytes) {
        const DeserializedBinaryPipelineCache decoded =
            deserializeBinaryPipelineCache(*persistedBytes, cache.environmentFingerprint());
        persistedEntryCount = decoded.entries.size();
        std::unordered_set<std::uint64_t> persistedIdentifiers;
        persistedIdentifiers.reserve(decoded.entries.size());
        for (const BinaryPipelineCacheEntryRecord& entry : decoded.entries) {
            persistedIdentifiers.insert(entry.pipelineIdentifierHash64);
        }
        reloadedComplete = (decoded.status == BinaryPipelineCacheLoadStatus::LoadedValid) &&
                           (decoded.entries.size() == expectedTotalRecords) &&
                           (persistedIdentifiers.size() == expectedTotalRecords);
    }

    const bool passed = allFlushesSucceeded && cleanAfterShutdown && concurrentRecordsAddedTotal > 0ULL &&
                        observedRemainingDirtyAfterFlush && reloadedComplete;
    std::printf("[pipeline-cache-test] concurrent-flush-generation: concurrentAdded=%llu dirtyAfterFlush=%d "
                "persisted=%zu/%llu pass=%d\n",
                static_cast<unsigned long long>(concurrentRecordsAddedTotal), observedRemainingDirtyAfterFlush ? 1 : 0,
                persistedEntryCount, static_cast<unsigned long long>(expectedTotalRecords), passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyPipelineCacheAndPrewarmGpu(render::device::GraphicsDevice&) {
    const ScopedTemporaryDirectory isolatedCache("pipeline-cache-contract");
    const ScopedTemporaryDirectory cancellationCache("pipeline-cache-cancel");
    const ScopedTemporaryDirectory concurrentFlushCache("pipeline-cache-concurrent-flush");
    const bool coldWarmAndFirstFramePassed =
        verifyColdAndWarmPrewarmAndZeroStutterFirstSurfaceFrame(isolatedCache.path());
    const bool selfHealingPassed = verifyCorruptAndEnvironmentInvalidationSelfHealing(isolatedCache.path());
    const bool cancellationPassed = verifyMidPrewarmCancellationAndShutdownSafety(cancellationCache.path());
    const bool concurrentFlushPassed = verifyConcurrentFlushPreservesDirtyGeneration(concurrentFlushCache.path());
    return coldWarmAndFirstFramePassed && selfHealingPassed && cancellationPassed && concurrentFlushPassed;
}

} // namespace derivean::application::test
