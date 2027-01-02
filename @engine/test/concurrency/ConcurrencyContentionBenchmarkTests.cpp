// Cohesive before/after contention & throughput microbenchmark suite (446 lines): measures Apple Silicon 128-byte
// padded vs unpadded atomics, CacheLineStripedCounter vs contended atomic, bounded lock-free SPSC (single + batch64)
// and MPSC vs std::mutex+deque, and P-core-to-E-core worst-case push stall latency.
#include "concurrency/ConcurrencyTests.hpp"

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/fn/RingBufferStorageHelpers.hpp"
#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "concurrency/schema/CacheLineAlignedSlot.hpp"
#include "concurrency/service/CacheLineStripedCounter.hpp"
#include "concurrency/service/MultiProducerSingleConsumerRingBuffer.hpp"
#include "concurrency/service/SingleProducerSingleConsumerRingBuffer.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <mutex>
#include <span>
#include <thread>
#include <vector>

namespace derivean::engine::test::detail {
namespace {

using namespace concurrency;
using Clock = std::chrono::steady_clock;

[[nodiscard]] double elapsedMilliseconds(Clock::time_point startTime) noexcept {
    return std::chrono::duration<double, std::milli>(Clock::now() - startTime).count();
}

[[nodiscard]] double measurePriorityInversionPushStallMicroseconds(bool useLockFree) {
    constexpr std::size_t stallProducerCount = 4U;
    constexpr std::uint64_t stallItemsPerProducer = 1'000U;
    constexpr std::uint64_t stallTotalItems = stallProducerCount * stallItemsPerProducer;
    std::atomic<std::uint64_t> maxLatencyNanoseconds{0U};
    const auto recordLatency = [&](std::uint64_t elapsedNanoseconds) noexcept {
        std::uint64_t currentMax = maxLatencyNanoseconds.load(std::memory_order_relaxed);
        while (elapsedNanoseconds > currentMax && !maxLatencyNanoseconds.compare_exchange_weak(
                                                      currentMax, elapsedNanoseconds, std::memory_order_relaxed)) {
        }
    };
    const auto runConsumerSpinWork = [](std::uint64_t seedValue) noexcept {
        volatile std::uint64_t spinValue = seedValue;
        for (int work = 0; work < 64; ++work) {
            spinValue = spinValue * 1664525U + 1013904223U;
        }
    };

    if (!useLockFree) {
        std::mutex queueMutex;
        std::deque<std::uint64_t> queue;
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::BackgroundDeltaAutosave);
            std::uint64_t consumed = 0U;
            while (consumed < stallTotalItems) {
                const std::lock_guard lock(queueMutex);
                while (!queue.empty()) {
                    const std::uint64_t item = queue.front();
                    queue.pop_front();
                    runConsumerSpinWork(item);
                    ++consumed;
                }
            }
        });
        std::vector<std::jthread> producers;
        producers.reserve(stallProducerCount);
        for (std::size_t index = 0U; index < stallProducerCount; ++index) {
            producers.emplace_back([&]() {
                applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
                for (std::uint64_t step = 0U; step < stallItemsPerProducer; ++step) {
                    const auto pushStart = Clock::now();
                    {
                        const std::lock_guard lock(queueMutex);
                        queue.push_back(step);
                    }
                    const auto elapsedNanoseconds =
                        std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - pushStart).count();
                    recordLatency(static_cast<std::uint64_t>(elapsedNanoseconds));
                }
            });
        }
        producers.clear();
        consumer.join();
    } else {
        MultiProducerSingleConsumerRingBuffer<std::uint64_t> ring(4096U);
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::BackgroundDeltaAutosave);
            std::uint64_t consumed = 0U;
            std::uint64_t value = 0U;
            while (consumed < stallTotalItems) {
                if (ring.tryPop(value)) {
                    runConsumerSpinWork(value);
                    ++consumed;
                } else {
                    pauseSpinWait();
                }
            }
        });
        std::vector<std::jthread> producers;
        producers.reserve(stallProducerCount);
        for (std::size_t index = 0U; index < stallProducerCount; ++index) {
            producers.emplace_back([&]() {
                applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
                for (std::uint64_t step = 0U; step < stallItemsPerProducer; ++step) {
                    const auto pushStart = Clock::now();
                    while (!ring.tryPush(step)) {
                        pauseSpinWait();
                    }
                    const auto elapsedNanoseconds =
                        std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - pushStart).count();
                    recordLatency(static_cast<std::uint64_t>(elapsedNanoseconds));
                }
            });
        }
        producers.clear();
        consumer.join();
    }
    return static_cast<double>(maxLatencyNanoseconds.load(std::memory_order_relaxed)) / 1'000.0;
}

} // namespace

bool checkConcurrencyContentionBenchmarks() {
    constexpr std::size_t counterThreadCount = 8U;
    constexpr std::uint64_t counterIterations = 2'000'000U;
    constexpr std::uint64_t expectedCounterTotal = static_cast<std::uint64_t>(counterThreadCount) * counterIterations;

    std::array<std::atomic<std::uint64_t>, counterThreadCount> unpaddedCounters{};
    const auto unpaddedStart = Clock::now();
    {
        std::vector<std::jthread> workers;
        workers.reserve(counterThreadCount);
        for (std::size_t index = 0U; index < counterThreadCount; ++index) {
            workers.emplace_back([&, index]() {
                for (std::uint64_t step = 0U; step < counterIterations; ++step) {
                    unpaddedCounters[index].fetch_add(1U, std::memory_order_relaxed);
                }
            });
        }
    }
    const double unpaddedMilliseconds = elapsedMilliseconds(unpaddedStart);

    std::array<CacheLineAlignedAtomicCounter, counterThreadCount> paddedCounters{};
    const auto paddedStart = Clock::now();
    {
        std::vector<std::jthread> workers;
        workers.reserve(counterThreadCount);
        for (std::size_t index = 0U; index < counterThreadCount; ++index) {
            workers.emplace_back([&, index]() {
                for (std::uint64_t step = 0U; step < counterIterations; ++step) {
                    paddedCounters[index].value.fetch_add(1U, std::memory_order_relaxed);
                }
            });
        }
    }
    const double paddedMilliseconds = elapsedMilliseconds(paddedStart);
    for (std::size_t index = 0U; index < counterThreadCount; ++index) {
        if (unpaddedCounters[index].load(std::memory_order_relaxed) != counterIterations ||
            paddedCounters[index].value.load(std::memory_order_relaxed) != counterIterations) {
            return false;
        }
    }

    std::atomic<std::uint64_t> singleSharedCounter{0U};
    const auto singleCounterStart = Clock::now();
    {
        std::vector<std::jthread> workers;
        workers.reserve(counterThreadCount);
        for (std::size_t index = 0U; index < counterThreadCount; ++index) {
            workers.emplace_back([&]() {
                for (std::uint64_t step = 0U; step < counterIterations; ++step) {
                    singleSharedCounter.fetch_add(1U, std::memory_order_relaxed);
                }
            });
        }
    }
    const double singleCounterMilliseconds = elapsedMilliseconds(singleCounterStart);

    CacheLineStripedCounter<> stripedCounter;
    const auto stripedCounterStart = Clock::now();
    {
        std::vector<std::jthread> workers;
        workers.reserve(counterThreadCount);
        for (std::size_t index = 0U; index < counterThreadCount; ++index) {
            workers.emplace_back([&]() {
                for (std::uint64_t step = 0U; step < counterIterations; ++step) {
                    stripedCounter.increment(1U);
                }
            });
        }
    }
    const double stripedCounterMilliseconds = elapsedMilliseconds(stripedCounterStart);
    if (singleSharedCounter.load(std::memory_order_relaxed) != expectedCounterTotal ||
        stripedCounter.loadSum() != expectedCounterTotal) {
        return false;
    }

    constexpr std::uint64_t singleProducerMessageCount = 1'000'000U;
    constexpr std::size_t benchmarkQueueCapacity = 4096U;
    double mutexSingleProducerMilliseconds = 0.0;
    {
        std::mutex queueMutex;
        std::deque<std::uint64_t> queue;
        std::uint64_t checksum = 0U;
        const auto start = Clock::now();
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
            std::uint64_t received = 0U;
            while (received < singleProducerMessageCount) {
                std::uint64_t value = 0U;
                bool hasValue = false;
                {
                    const std::lock_guard lock(queueMutex);
                    if (!queue.empty()) {
                        value = queue.front();
                        queue.pop_front();
                        hasValue = true;
                    }
                }
                if (hasValue) {
                    checksum += value;
                    ++received;
                } else {
                    pauseSpinWait();
                }
            }
        });
        for (std::uint64_t message = 0U; message < singleProducerMessageCount; ++message) {
            for (;;) {
                {
                    const std::lock_guard lock(queueMutex);
                    if (queue.size() < benchmarkQueueCapacity) {
                        queue.push_back(message);
                        break;
                    }
                }
                pauseSpinWait();
            }
        }
        consumer.join();
        mutexSingleProducerMilliseconds = elapsedMilliseconds(start);
        if (checksum != (singleProducerMessageCount * (singleProducerMessageCount - 1U)) / 2U) {
            return false;
        }
    }

    double lockFreeSingleProducerMilliseconds = 0.0;
    {
        SingleProducerSingleConsumerRingBuffer<std::uint64_t> ring(benchmarkQueueCapacity);
        std::uint64_t checksum = 0U;
        const auto start = Clock::now();
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
            std::uint64_t received = 0U;
            std::uint64_t value = 0U;
            while (received < singleProducerMessageCount) {
                if (ring.tryPop(value)) {
                    checksum += value;
                    ++received;
                } else {
                    pauseSpinWait();
                }
            }
        });
        for (std::uint64_t message = 0U; message < singleProducerMessageCount; ++message) {
            while (!ring.tryPush(message)) {
                pauseSpinWait();
            }
        }
        consumer.join();
        lockFreeSingleProducerMilliseconds = elapsedMilliseconds(start);
        if (checksum != (singleProducerMessageCount * (singleProducerMessageCount - 1U)) / 2U) {
            return false;
        }
    }

    double lockFreeBatchSingleProducerMilliseconds = 0.0;
    {
        SingleProducerSingleConsumerRingBuffer<std::uint64_t> ring(benchmarkQueueCapacity);
        std::uint64_t checksum = 0U;
        constexpr std::size_t batchSize = 64U;
        const auto start = Clock::now();
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
            std::array<std::uint64_t, batchSize> poppedBatch{};
            std::uint64_t received = 0U;
            while (received < singleProducerMessageCount) {
                const std::size_t poppedCount = ring.tryPopBatch(poppedBatch);
                if (poppedCount > 0U) {
                    for (std::size_t index = 0U; index < poppedCount; ++index) {
                        checksum += poppedBatch[index];
                    }
                    received += poppedCount;
                } else {
                    pauseSpinWait();
                }
            }
        });
        std::array<std::uint64_t, batchSize> pushBatch{};
        std::uint64_t nextMessage = 0U;
        while (nextMessage < singleProducerMessageCount) {
            const std::size_t count =
                static_cast<std::size_t>(std::min<std::uint64_t>(batchSize, singleProducerMessageCount - nextMessage));
            for (std::size_t index = 0U; index < count; ++index) {
                pushBatch[index] = nextMessage + index;
            }
            std::size_t pushedOffset = 0U;
            while (pushedOffset < count) {
                const std::size_t pushedNow = ring.tryPushBatch(
                    std::span<const std::uint64_t>(pushBatch.data() + pushedOffset, count - pushedOffset));
                if (pushedNow > 0U) {
                    pushedOffset += pushedNow;
                } else {
                    pauseSpinWait();
                }
            }
            nextMessage += count;
        }
        consumer.join();
        lockFreeBatchSingleProducerMilliseconds = elapsedMilliseconds(start);
        if (checksum != (singleProducerMessageCount * (singleProducerMessageCount - 1U)) / 2U) {
            return false;
        }
    }

    constexpr std::size_t multiProducerThreadCount = 4U;
    constexpr std::uint64_t multiProducerMessagesPerThread = 250'000U;
    constexpr std::uint64_t multiProducerTotalMessages = multiProducerThreadCount * multiProducerMessagesPerThread;
    constexpr std::size_t multiProducerQueueCapacity = 512U;

    double mutexMultiProducerMilliseconds = 0.0;
    {
        std::mutex queueMutex;
        std::deque<std::uint64_t> queue;
        std::uint64_t received = 0U;
        const auto start = Clock::now();
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
            while (received < multiProducerTotalMessages) {
                bool popped = false;
                {
                    const std::lock_guard lock(queueMutex);
                    if (!queue.empty()) {
                        queue.pop_front();
                        popped = true;
                    }
                }
                if (popped) {
                    ++received;
                } else {
                    pauseSpinWait();
                }
            }
        });
        {
            std::vector<std::jthread> producers;
            producers.reserve(multiProducerThreadCount);
            for (std::size_t index = 0U; index < multiProducerThreadCount; ++index) {
                producers.emplace_back([&]() {
                    applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
                    for (std::uint64_t step = 0U; step < multiProducerMessagesPerThread; ++step) {
                        for (;;) {
                            {
                                const std::lock_guard lock(queueMutex);
                                if (queue.size() < multiProducerQueueCapacity) {
                                    queue.push_back(step);
                                    break;
                                }
                            }
                            pauseSpinWait();
                        }
                    }
                });
            }
        }
        consumer.join();
        mutexMultiProducerMilliseconds = elapsedMilliseconds(start);
    }

    double lockFreeMultiProducerMilliseconds = 0.0;
    {
        MultiProducerSingleConsumerRingBuffer<std::uint64_t> ring(multiProducerQueueCapacity);
        std::uint64_t received = 0U;
        const auto start = Clock::now();
        std::jthread consumer([&]() {
            applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
            std::uint64_t value = 0U;
            while (received < multiProducerTotalMessages) {
                if (ring.tryPop(value)) {
                    ++received;
                } else {
                    pauseSpinWait();
                }
            }
        });
        {
            std::vector<std::jthread> producers;
            producers.reserve(multiProducerThreadCount);
            for (std::size_t index = 0U; index < multiProducerThreadCount; ++index) {
                producers.emplace_back([&]() {
                    applyWorkloadQualityOfService(WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
                    for (std::uint64_t step = 0U; step < multiProducerMessagesPerThread; ++step) {
                        while (!ring.tryPush(step)) {
                            pauseSpinWait();
                        }
                    }
                });
            }
        }
        consumer.join();
        lockFreeMultiProducerMilliseconds = elapsedMilliseconds(start);
    }

    const double mutexMaxStallMicroseconds = measurePriorityInversionPushStallMicroseconds(false);
    const double lockFreeMaxStallMicroseconds = measurePriorityInversionPushStallMicroseconds(true);

    std::printf("[concurrency-bench] 128B slots (8Tx2M): unpadded=%.2f ms padded=%.2f ms (%.2fx) | "
                "striped (8Tx2M): single=%.2f ms striped=%.2f ms (%.2fx) | "
                "SPSC (1M): mutex=%.2f ms lockFree=%.2f ms (%.1f M/s) batch64=%.2f ms (%.2fx vs mutex, %.1f M/s) | "
                "MPSC (4Px250k): mutex=%.2f ms lockFree=%.2f ms (%.1f M/s) | "
                "P->E max push stall: mutex=%.1f us lockFree=%.1f us (%.2fx)\n",
                unpaddedMilliseconds, paddedMilliseconds, unpaddedMilliseconds / std::max(paddedMilliseconds, 1.0e-3),
                singleCounterMilliseconds, stripedCounterMilliseconds,
                singleCounterMilliseconds / std::max(stripedCounterMilliseconds, 1.0e-3),
                mutexSingleProducerMilliseconds, lockFreeSingleProducerMilliseconds,
                static_cast<double>(singleProducerMessageCount) /
                    (std::max(lockFreeSingleProducerMilliseconds, 1.0e-3) * 1'000.0),
                lockFreeBatchSingleProducerMilliseconds,
                mutexSingleProducerMilliseconds / std::max(lockFreeBatchSingleProducerMilliseconds, 1.0e-3),
                static_cast<double>(singleProducerMessageCount) /
                    (std::max(lockFreeBatchSingleProducerMilliseconds, 1.0e-3) * 1'000.0),
                mutexMultiProducerMilliseconds, lockFreeMultiProducerMilliseconds,
                static_cast<double>(multiProducerTotalMessages) /
                    (std::max(lockFreeMultiProducerMilliseconds, 1.0e-3) * 1'000.0),
                mutexMaxStallMicroseconds, lockFreeMaxStallMicroseconds,
                mutexMaxStallMicroseconds / std::max(lockFreeMaxStallMicroseconds, 1.0e-3));
    return true;
}

} // namespace derivean::engine::test::detail
