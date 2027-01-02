#include "concurrency/ConcurrencyTests.hpp"

#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "concurrency/service/ScopedThreadQualityOfService.hpp"
#include "planet-persistence/fn/DirtyChunkDeltaAutosave.hpp"
#include "planet-persistence/service/AsyncPlanetDeltaAutosaveWorker.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <format>
#include <thread>
#include <vector>

namespace derivean::engine::test::detail {
namespace {

using namespace concurrency;
using Clock = std::chrono::steady_clock;

[[nodiscard]] bool verifyQualityOfServiceRoutingAndPools() {
    using core::threading::ThreadQualityOfService;
    if (resolveThreadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics) !=
            ThreadQualityOfService::PerformanceCore ||
        resolveThreadQualityOfService(WorkloadQualityOfServiceClass::ForegroundSurfaceStepping) !=
            ThreadQualityOfService::PerformanceCore ||
        resolveThreadQualityOfService(WorkloadQualityOfServiceClass::ForegroundAudioSynthesis) !=
            ThreadQualityOfService::PerformanceCore ||
        resolveThreadQualityOfService(WorkloadQualityOfServiceClass::BackgroundStreamingPreparation) !=
            ThreadQualityOfService::Utility ||
        resolveThreadQualityOfService(WorkloadQualityOfServiceClass::BackgroundCheckpointCompression) !=
            ThreadQualityOfService::EfficiencyCore ||
        resolveThreadQualityOfService(WorkloadQualityOfServiceClass::BackgroundDeltaAutosave) !=
            ThreadQualityOfService::EfficiencyCore) {
        std::fprintf(stderr, "[FAIL] concurrency: WorkloadQualityOfServiceClass mapping mismatch\n");
        return false;
    }

    const auto verifyThreadAppliedClass = [](WorkloadQualityOfServiceClass workloadClass) -> bool {
        const ThreadQualityOfService expected = resolveThreadQualityOfService(workloadClass);
        bool matched = false;
        std::jthread probeThread([&]() {
            applyWorkloadQualityOfService(workloadClass);
            const auto observed = queryCurrentThreadQualityOfService();
            matched = !observed.has_value() || *observed == expected;
            const WorkloadQualityOfServiceClass oppositeClass =
                expected == ThreadQualityOfService::EfficiencyCore
                    ? WorkloadQualityOfServiceClass::ForegroundCollisionPhysics
                    : WorkloadQualityOfServiceClass::BackgroundDeltaAutosave;
            {
                const ScopedThreadQualityOfService overrideGuard(oppositeClass);
                const auto insideOverride = queryCurrentThreadQualityOfService();
                if (insideOverride.has_value() && *insideOverride != resolveThreadQualityOfService(oppositeClass)) {
                    matched = false;
                }
            }
            const auto restored = queryCurrentThreadQualityOfService();
            if (restored.has_value() && *restored != expected) {
                matched = false;
            }
        });
        probeThread.join();
        return matched;
    };

    if (!verifyThreadAppliedClass(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics) ||
        !verifyThreadAppliedClass(WorkloadQualityOfServiceClass::BackgroundStreamingPreparation) ||
        !verifyThreadAppliedClass(WorkloadQualityOfServiceClass::BackgroundDeltaAutosave)) {
        std::fprintf(stderr, "[FAIL] concurrency: live OS QoS application or scoped restore check failed\n");
        return false;
    }

    const auto performanceLease = workerPool::tryAcquireSharedPerformanceWorkQueueLease();
    const auto efficiencyLease = workerPool::tryAcquireSharedEfficiencyWorkQueueLease();
    if (!performanceLease || !efficiencyLease) {
        std::fprintf(stderr, "[FAIL] concurrency: failed to lease Performance or Efficiency shared WorkQueue\n");
        return false;
    }
    std::atomic<std::uint64_t> batchAccumulator{0U};
    performanceLease.workQueue()->runBatch(16U, [&](std::size_t index) noexcept {
        batchAccumulator.fetch_add(index + 1U, std::memory_order_relaxed);
    });
    efficiencyLease.workQueue()->runBatch(16U, [&](std::size_t index) noexcept {
        batchAccumulator.fetch_add(index + 1U, std::memory_order_relaxed);
    });
    if (batchAccumulator.load(std::memory_order_relaxed) != 272U) {
        std::fprintf(stderr, "[FAIL] concurrency: QoS-routed WorkQueue batch sum mismatch\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyAsyncEfficiencyCoreDeltaAutosaveWorker() {
    using namespace planetPersistence;
    const auto stamp = Clock::now().time_since_epoch().count();
    const std::filesystem::path temporaryDirectory =
        std::filesystem::temp_directory_path() / std::format("derivean_async_delta_test_{}", stamp);
    std::filesystem::create_directories(temporaryDirectory);

    struct DirectoryCleanupGuard final {
        std::filesystem::path directoryPath;

        ~DirectoryCleanupGuard() noexcept {
            std::error_code removeError;
            std::filesystem::remove_all(directoryPath, removeError);
        }
    };

    const DirectoryCleanupGuard cleanupGuard{.directoryPath = temporaryDirectory};
    const std::filesystem::path deltaPath = temporaryDirectory / "async_test.drvdelta";

    std::array<std::uint8_t, 32> identityHash{};
    for (std::size_t byteIndex = 0U; byteIndex < identityHash.size(); ++byteIndex) {
        identityHash[byteIndex] = static_cast<std::uint8_t>(byteIndex * 7U + 3U);
    }

    AsyncPlanetDeltaAutosaveWorker worker;
    if (!worker.enqueueBindToArchiveCheckpoint(identityHash, 10U, 42U)) {
        return false;
    }

    {
        std::vector<std::jthread> producers;
        producers.reserve(4U);
        for (std::uint32_t producerIndex = 0U; producerIndex < 4U; ++producerIndex) {
            producers.emplace_back([&, producerIndex]() {
                for (std::int32_t chunkOffset = 0; chunkOffset < 4; ++chunkOffset) {
                    DirtySurfaceChunkDelta delta{};
                    delta.chunkKey = SurfaceChunkKey{
                        .hostColumnIndex = producerIndex,
                        .chunkCoordinateEast = chunkOffset,
                        .chunkCoordinateNorth = -chunkOffset,
                        .levelOfDetail = 0U,
                    };
                    delta.cellDeltas.push_back(SurfaceChunkCellDelta{
                        .localCellIndex = static_cast<std::uint16_t>(chunkOffset * 8),
                        .materialConstituentIdentifier = 2U,
                        .heightDeltaMeters = -0.25f * static_cast<float>(chunkOffset + 1),
                    });
                    while (!worker.enqueueDirtyChunkDelta(delta)) {
                        std::this_thread::yield();
                    }
                }
            });
        }
    }

    SurfaceEditDeltaRecord editRecord{};
    editRecord.editSequenceIdentifier = 7U;
    editRecord.influenceRadiusMeters = 4.0;
    if (!worker.enqueueSurfaceEditDelta(editRecord)) {
        return false;
    }
    const std::uint64_t flushToken = worker.requestFlush(deltaPath);
    if (flushToken == 0U) {
        return false;
    }
    worker.waitForFlushCompletion(flushToken);

    const AsyncDeltaAutosaveTelemetry telemetry = worker.telemetry();
    const auto loadedSidecar = loadDirtyChunkDeltaAutosave(deltaPath, identityHash, 10U);
    if (!telemetry.workerRoutedToEfficiencyCore || telemetry.completedFlushCount != 1U ||
        telemetry.failedFlushCount != 0U || !loadedSidecar || loadedSidecar->chunkDeltas.size() != 16U ||
        loadedSidecar->surfaceEditDeltas.size() != 1U) {
        std::fprintf(stderr,
                     "[FAIL] concurrency: AsyncPlanetDeltaAutosaveWorker failed (efficiencyCore=%d flushes=%llu "
                     "fails=%llu loaded=%d chunks=%zu)\n",
                     telemetry.workerRoutedToEfficiencyCore ? 1 : 0,
                     static_cast<unsigned long long>(telemetry.completedFlushCount),
                     static_cast<unsigned long long>(telemetry.failedFlushCount), loadedSidecar.has_value() ? 1 : 0,
                     loadedSidecar.has_value() ? loadedSidecar->chunkDeltas.size() : 0U);
        return false;
    }
    worker.shutdown(false);
    return true;
}

} // namespace

bool checkConcurrencyQualityOfServiceAndAutosave() {
    return verifyQualityOfServiceRoutingAndPools() && verifyAsyncEfficiencyCoreDeltaAutosaveWorker();
}

} // namespace derivean::engine::test::detail
