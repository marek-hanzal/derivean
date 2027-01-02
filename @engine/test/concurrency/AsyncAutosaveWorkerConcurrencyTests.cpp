#include "concurrency/ConcurrencyTests.hpp"

#include "planet-persistence/service/AsyncPlanetDeltaAutosaveWorker.hpp"

#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <format>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace derivean::engine::test::detail {
namespace {

using namespace planetPersistence;
using SteadyClock = std::chrono::steady_clock;

[[nodiscard]] bool waitForAtomicFlagWithTimeout(const std::atomic<bool>& flag, std::chrono::milliseconds timeout) {
    const auto deadline = SteadyClock::now() + timeout;
    while (!flag.load(std::memory_order_acquire)) {
        if (SteadyClock::now() >= deadline) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    return true;
}

[[nodiscard]] bool verifyShutdownWithoutDrainWakesBlockedWaiter() {
    std::atomic<bool> enteredFirstFlush{false};
    std::atomic<bool> releaseFirstFlush{false};

    AsyncPlanetDeltaAutosaveWorker worker(
        defaultArchiveCompressionLevel, nullptr, AsyncPlanetDeltaAutosaveWorker::defaultCommandQueueCapacity,
        [&](PlanetDeltaAutosaveService&, const std::filesystem::path& deltaPath, FileDurabilityMode,
            bool) -> std::expected<DirtyChunkDeltaAutosaveReport, std::string> {
            enteredFirstFlush.store(true, std::memory_order_release);
            static_cast<void>(waitForAtomicFlagWithTimeout(releaseFirstFlush, std::chrono::milliseconds(2000)));
            return DirtyChunkDeltaAutosaveReport{
                .deltaFilePath = deltaPath,
                .wroteDeltaToDisk = true,
            };
        });

    const std::uint64_t firstFlushToken = worker.requestFlush("first_flush.drvdelta");
    const std::uint64_t secondFlushToken = worker.requestFlush("second_flush.drvdelta");
    if (firstFlushToken == 0U || secondFlushToken <= firstFlushToken ||
        !waitForAtomicFlagWithTimeout(enteredFirstFlush, std::chrono::milliseconds(1000))) {
        releaseFirstFlush.store(true, std::memory_order_release);
        std::fprintf(stderr, "[FAIL] concurrency: worker failed to enter gated first flush\n");
        return false;
    }

    std::atomic<bool> waiterStarted{false};
    std::atomic<bool> waiterReturned{false};
    std::jthread waiterThread([&]() {
        waiterStarted.store(true, std::memory_order_release);
        worker.waitForFlushCompletion(secondFlushToken);
        waiterReturned.store(true, std::memory_order_release);
    });
    if (!waitForAtomicFlagWithTimeout(waiterStarted, std::chrono::milliseconds(1000))) {
        releaseFirstFlush.store(true, std::memory_order_release);
        return false;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(5));

    std::atomic<bool> shutdownFinished{false};
    std::jthread shutdownThread([&]() {
        worker.shutdown(false);
        shutdownFinished.store(true, std::memory_order_release);
    });

    // shutdown(false) must wake the waiter blocked on skipped secondFlushToken even before firstFlush releases.
    const bool waiterWokePromptly = waitForAtomicFlagWithTimeout(waiterReturned, std::chrono::milliseconds(1000));
    releaseFirstFlush.store(true, std::memory_order_release);
    const bool shutdownJoinedPromptly = waitForAtomicFlagWithTimeout(shutdownFinished, std::chrono::milliseconds(1000));
    waiterThread.join();
    shutdownThread.join();

    if (!waiterWokePromptly || !shutdownJoinedPromptly) {
        std::fprintf(stderr, "[FAIL] concurrency: shutdown(false) deadlocked waitForFlushCompletion\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyFlushExceptionWakesWaiterAndRecovers() {
    std::atomic<std::uint32_t> invocationIndex{0U};

    AsyncPlanetDeltaAutosaveWorker worker(
        defaultArchiveCompressionLevel, nullptr, AsyncPlanetDeltaAutosaveWorker::defaultCommandQueueCapacity,
        [&](PlanetDeltaAutosaveService&, const std::filesystem::path& deltaPath, FileDurabilityMode,
            bool) -> std::expected<DirtyChunkDeltaAutosaveReport, std::string> {
            const std::uint32_t callNumber = invocationIndex.fetch_add(1U, std::memory_order_relaxed);
            if (callNumber == 0U) {
                throw std::runtime_error("Simulated standard exception during flush");
            }
            if (callNumber == 1U) {
                throw std::logic_error("Simulated secondary exception during flush");
            }
            return DirtyChunkDeltaAutosaveReport{
                .deltaFilePath = deltaPath,
                .wroteDeltaToDisk = true,
            };
        });

    const std::uint64_t standardExceptionToken = worker.requestFlush("throws_standard.drvdelta");
    if (standardExceptionToken == 0U) {
        return false;
    }
    std::atomic<bool> firstWaitDone{false};
    std::jthread firstWaiter([&]() {
        worker.waitForFlushCompletion(standardExceptionToken);
        firstWaitDone.store(true, std::memory_order_release);
    });
    if (!waitForAtomicFlagWithTimeout(firstWaitDone, std::chrono::milliseconds(1000))) {
        worker.shutdown(false);
        std::fprintf(stderr, "[FAIL] concurrency: std::exception during flush deadlocked waitForFlushCompletion\n");
        return false;
    }
    firstWaiter.join();
    const std::string recordedError = worker.lastErrorMessage();

    const std::uint64_t unknownExceptionToken = worker.requestFlush("throws_unknown.drvdelta");
    const std::uint64_t recoveryFlushToken = worker.requestFlush("recovers.drvdelta");
    if (unknownExceptionToken == 0U || recoveryFlushToken <= unknownExceptionToken) {
        return false;
    }
    std::atomic<bool> recoveryWaitDone{false};
    std::jthread recoveryWaiter([&]() {
        worker.waitForFlushCompletion(recoveryFlushToken);
        recoveryWaitDone.store(true, std::memory_order_release);
    });
    if (!waitForAtomicFlagWithTimeout(recoveryWaitDone, std::chrono::milliseconds(1000))) {
        worker.shutdown(false);
        std::fprintf(stderr, "[FAIL] concurrency: unknown exception during flush deadlocked waitForFlushCompletion\n");
        return false;
    }
    recoveryWaiter.join();

    const AsyncDeltaAutosaveTelemetry telemetry = worker.telemetry();
    worker.shutdown(true);
    if (recordedError.find("Simulated standard exception during flush") == std::string::npos ||
        telemetry.failedFlushCount != 2U || telemetry.completedFlushCount != 1U ||
        telemetry.lastCompletedFlushSequence != recoveryFlushToken) {
        std::fprintf(
            stderr,
            "[FAIL] concurrency: exception flush telemetry mismatch (completed=%llu failed=%llu sequence=%llu)\n",
            static_cast<unsigned long long>(telemetry.completedFlushCount),
            static_cast<unsigned long long>(telemetry.failedFlushCount),
            static_cast<unsigned long long>(telemetry.lastCompletedFlushSequence));
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyConcurrentMultiProducerFlushSequenceOrdering() {
    std::mutex executedPathsMutex;
    std::set<std::string> executedPaths;

    AsyncPlanetDeltaAutosaveWorker worker(defaultArchiveCompressionLevel, nullptr, 512U,
                                          [&](PlanetDeltaAutosaveService&, const std::filesystem::path& deltaPath,
                                              FileDurabilityMode,
                                              bool) -> std::expected<DirtyChunkDeltaAutosaveReport, std::string> {
                                              std::this_thread::yield();
                                              {
                                                  const std::lock_guard lock(executedPathsMutex);
                                                  executedPaths.insert(deltaPath.string());
                                              }
                                              return DirtyChunkDeltaAutosaveReport{
                                                  .deltaFilePath = deltaPath,
                                                  .wroteDeltaToDisk = true,
                                              };
                                          });

    constexpr std::uint32_t producerCount = 4U;
    constexpr std::uint32_t flushesPerProducer = 25U;
    std::atomic<bool> orderingViolated{false};
    {
        std::vector<std::jthread> producers;
        producers.reserve(producerCount);
        for (std::uint32_t producerIndex = 0U; producerIndex < producerCount; ++producerIndex) {
            producers.emplace_back([&, producerIndex]() {
                for (std::uint32_t iteration = 0U; iteration < flushesPerProducer; ++iteration) {
                    const std::string pathLabel =
                        std::format("producer_{}_flush_{}.drvdelta", producerIndex, iteration);
                    std::uint64_t flushToken = 0U;
                    while ((flushToken = worker.requestFlush(pathLabel)) == 0U) {
                        std::this_thread::yield();
                    }
                    worker.waitForFlushCompletion(flushToken);
                    const std::lock_guard lock(executedPathsMutex);
                    if (!executedPaths.contains(pathLabel)) {
                        orderingViolated.store(true, std::memory_order_release);
                        return;
                    }
                }
            });
        }
    }

    const AsyncDeltaAutosaveTelemetry telemetry = worker.telemetry();
    worker.shutdown(true);
    const std::uint64_t expectedFlushes =
        static_cast<std::uint64_t>(producerCount) * static_cast<std::uint64_t>(flushesPerProducer);
    if (orderingViolated.load(std::memory_order_acquire) || telemetry.completedFlushCount != expectedFlushes ||
        telemetry.failedFlushCount != 0U || telemetry.lastCompletedFlushSequence != expectedFlushes) {
        std::fprintf(stderr,
                     "[FAIL] concurrency: MPSC flush ordering violated (violated=%d completed=%llu expected=%llu)\n",
                     orderingViolated.load(std::memory_order_acquire) ? 1 : 0,
                     static_cast<unsigned long long>(telemetry.completedFlushCount),
                     static_cast<unsigned long long>(expectedFlushes));
        return false;
    }
    return true;
}

} // namespace

bool checkAsyncAutosaveWorkerConcurrencyContracts() {
    return verifyShutdownWithoutDrainWakesBlockedWaiter() && verifyFlushExceptionWakesWaiterAndRecovers() &&
           verifyConcurrentMultiProducerFlushSequenceOrdering();
}

} // namespace derivean::engine::test::detail
