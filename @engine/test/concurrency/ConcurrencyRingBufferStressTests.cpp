// Cohesive concurrency layout, edge-case, and high-contention stress suite (347 lines): verifies 128-byte Apple
// Silicon alignment & offsetof separation across audited engine types, move-only & exception-safe ring operations,
// 2M-message SPSC stress, 1.2M-message 4-producer MPSC stress, striped counter accuracy, and lock-free object pooling.
#include "concurrency/ConcurrencyTests.hpp"

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/schema/CacheLineAlignedSlot.hpp"
#include "concurrency/service/BoundedLockFreeObjectPool.hpp"
#include "concurrency/service/CacheLineStripedCounter.hpp"
#include "concurrency/service/MultiProducerSingleConsumerRingBuffer.hpp"
#include "concurrency/service/SingleProducerSingleConsumerRingBuffer.hpp"
#include "frame-arena/service/LinearBumpArena.hpp"
#include "planet-persistence/service/AsyncPlanetDeltaAutosaveWorker.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-flow-patch/schema/StripThermalLedgerAccumulators.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "surface-player-collision/service/AsyncCollisionMeshShapeBuilder.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace concurrency;

struct ThrowingPayload {
    std::uint64_t value = 0U;

    explicit ThrowingPayload(std::uint64_t inputValue, bool shouldThrow) : value(inputValue) {
        if (shouldThrow) {
            throw std::runtime_error("Simulated payload construction failure");
        }
    }

    ThrowingPayload(ThrowingPayload&& other) noexcept : value(other.value) {
    }

    ThrowingPayload& operator=(ThrowingPayload&& other) noexcept {
        value = other.value;
        return *this;
    }

    ThrowingPayload(const ThrowingPayload&) = delete;
    ThrowingPayload& operator=(const ThrowingPayload&) = delete;
};

struct TaggedProducerMessage {
    std::uint32_t producerIdentifier = 0U;
    std::uint32_t sequenceNumber = 0U;
};

// Compile-time 128-byte Apple Silicon cache-line alignment & separation invariants across audited engine owners.
static_assert(cacheLineAlignmentBytes == 128U);
static_assert(alignof(CacheLineAlignedSlot<std::uint64_t>) == 128U);
static_assert(sizeof(CacheLineAlignedSlot<std::uint64_t>) == 128U);
static_assert(alignof(CacheLineAlignedAtomicCounter) == 128U);
static_assert(sizeof(CacheLineAlignedAtomicCounter) == 128U);
static_assert(alignof(CacheLineStripedCounter<>) == 128U);
static_assert(CacheLineStripedCounter<>::stripeStrideBytes() == 128U);
static_assert(alignof(SingleProducerSingleConsumerRingBuffer<std::uint64_t>) == 128U);
static_assert(SingleProducerSingleConsumerRingBuffer<std::uint64_t>::isLockFree());
static_assert(SingleProducerSingleConsumerRingBuffer<std::uint64_t>::descriptorToProducerOffsetBytes() >= 128U);
static_assert(SingleProducerSingleConsumerRingBuffer<std::uint64_t>::producerConsumerOffsetDistanceBytes() >= 128U);
static_assert(alignof(MultiProducerSingleConsumerRingBuffer<std::uint64_t>) == 128U);
static_assert(MultiProducerSingleConsumerRingBuffer<std::uint64_t>::isLockFree());
static_assert(MultiProducerSingleConsumerRingBuffer<std::uint64_t>::descriptorToProducerOffsetBytes() >= 128U);
static_assert(MultiProducerSingleConsumerRingBuffer<std::uint64_t>::producerConsumerOffsetDistanceBytes() >= 128U);
static_assert(MultiProducerSingleConsumerRingBuffer<std::uint64_t>::slotStrideBytes() >= 128U);
static_assert((MultiProducerSingleConsumerRingBuffer<std::uint64_t>::slotStrideBytes() % 128U) == 0U);
static_assert(alignof(frameArena::LinearBumpArena) == 128U);
static_assert(alignof(surfaceFlowPatch::StripThermalLedgerAccumulators) == 128U);
static_assert((sizeof(surfaceFlowPatch::StripThermalLedgerAccumulators) % 128U) == 0U);
static_assert(alignof(surfaceFlowPatch::SurfaceFlowTileCatchUpWorker) == 128U);
static_assert(alignof(surfaceExplorer::AsyncCollisionMeshShapeBuilder) == 128U);
static_assert(alignof(stratifiedContinuum::StratifiedMatterVolumeTileCache) == 128U);
static_assert(alignof(planetPersistence::ZstdDictionaryCodec) == 128U);
static_assert(alignof(planetPersistence::AsyncPlanetDeltaAutosaveWorker) == 128U);

[[nodiscard]] bool verifyCacheLineAlignmentAtRuntime() {
    std::vector<CacheLineAlignedSlot<std::uint64_t>> alignedSlots(8U);
    for (std::size_t index = 0U; index < alignedSlots.size(); ++index) {
        const auto address = reinterpret_cast<std::uintptr_t>(&alignedSlots[index]);
        if ((address % cacheLineAlignmentBytes) != 0U) {
            std::fprintf(stderr, "[FAIL] concurrency: CacheLineAlignedSlot[%zu] misaligned (%zu)\n", index,
                         static_cast<std::size_t>(address % cacheLineAlignmentBytes));
            return false;
        }
        if (index > 0U) {
            const auto previousAddress = reinterpret_cast<std::uintptr_t>(&alignedSlots[index - 1U]);
            if (address - previousAddress < cacheLineAlignmentBytes) {
                std::fprintf(stderr, "[FAIL] concurrency: adjacent CacheLineAlignedSlot stride < 128 B\n");
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] bool verifyEdgeCasesMoveOnlyAndExceptionSafety() {
    // 1. SPSC full/empty wrap-around, move-only unique_ptr ownership, tryPushMoveOnSuccess non-destructive on full.
    SingleProducerSingleConsumerRingBuffer<std::unique_ptr<std::uint64_t>> singleQueue(4U);
    if (singleQueue.capacity() != 4U || !singleQueue.empty()) {
        std::fprintf(stderr, "[FAIL] concurrency: SPSC initial capacity/empty check failed\n");
        return false;
    }
    for (std::uint64_t round = 0U; round < 5U; ++round) {
        for (std::uint64_t item = 0U; item < 4U; ++item) {
            if (!singleQueue.tryPush(std::make_unique<std::uint64_t>(round * 100U + item))) {
                std::fprintf(stderr, "[FAIL] concurrency: SPSC push failed within capacity\n");
                return false;
            }
        }
        auto overflowPointer = std::make_unique<std::uint64_t>(9999U);
        if (singleQueue.tryPushMoveOnSuccess(overflowPointer) || !overflowPointer || *overflowPointer != 9999U) {
            std::fprintf(stderr, "[FAIL] concurrency: SPSC tryPushMoveOnSuccess mutated payload on full queue\n");
            return false;
        }
        for (std::uint64_t item = 0U; item < 4U; ++item) {
            auto popped = singleQueue.tryPop();
            if (!popped.has_value() || !(*popped) || **popped != round * 100U + item) {
                std::fprintf(stderr, "[FAIL] concurrency: SPSC wrap-around pop mismatch\n");
                return false;
            }
        }
        if (singleQueue.tryPop().has_value() || !singleQueue.empty()) {
            std::fprintf(stderr, "[FAIL] concurrency: SPSC should be empty after draining\n");
            return false;
        }
    }

    // 2. MPSC throwing-constructor exception safety: throwing emplace must not wedge subsequent items.
    MultiProducerSingleConsumerRingBuffer<ThrowingPayload> throwingQueue(4U);
    if (!throwingQueue.tryEmplace(11U, false)) {
        return false;
    }
    bool caughtExpectedException = false;
    try {
        static_cast<void>(throwingQueue.tryEmplace(22U, true));
    } catch (const std::runtime_error&) {
        caughtExpectedException = true;
    }
    if (!caughtExpectedException || !throwingQueue.tryEmplace(33U, false)) {
        std::fprintf(stderr, "[FAIL] concurrency: MPSC exception-safety test failed\n");
        return false;
    }
    const auto firstPopped = throwingQueue.tryPop();
    const auto secondPopped = throwingQueue.tryPop();
    if (!firstPopped.has_value() || firstPopped->value != 11U || !secondPopped.has_value() ||
        secondPopped->value != 33U || throwingQueue.tryPop().has_value()) {
        std::fprintf(stderr, "[FAIL] concurrency: MPSC wedged or corrupted after throwing emplace\n");
        return false;
    }

    // 3. MPSC move-only unique_ptr & non-destructive full push.
    MultiProducerSingleConsumerRingBuffer<std::unique_ptr<std::uint64_t>> multiPointerQueue(4U);
    for (std::uint64_t index = 0U; index < 4U; ++index) {
        if (!multiPointerQueue.tryPush(std::make_unique<std::uint64_t>(index + 1U))) {
            return false;
        }
    }
    auto rejectedPointer = std::make_unique<std::uint64_t>(777U);
    if (multiPointerQueue.tryPushMoveOnSuccess(rejectedPointer) || !rejectedPointer || *rejectedPointer != 777U) {
        std::fprintf(stderr, "[FAIL] concurrency: MPSC full tryPushMoveOnSuccess consumed rejected unique_ptr\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySingleProducerSingleConsumerStress() {
    constexpr std::uint64_t totalMessages = 2'000'000U;
    SingleProducerSingleConsumerRingBuffer<std::uint64_t> ringBuffer(1024U);
    std::atomic<bool> orderingFailed{false};
    std::uint64_t consumedCount = 0U;

    std::jthread consumer([&]() {
        std::uint64_t expectedSequence = 0U;
        while (expectedSequence < totalMessages) {
            std::uint64_t value = 0U;
            if (ringBuffer.tryPop(value)) {
                if (value != expectedSequence) {
                    orderingFailed.store(true, std::memory_order_relaxed);
                    return;
                }
                ++expectedSequence;
            }
        }
        consumedCount = expectedSequence;
    });

    for (std::uint64_t sequence = 0U; sequence < totalMessages; ++sequence) {
        while (!ringBuffer.tryPush(sequence)) {
            if (orderingFailed.load(std::memory_order_relaxed)) {
                return false;
            }
        }
    }
    consumer.join();
    if (orderingFailed.load(std::memory_order_relaxed) || consumedCount != totalMessages || !ringBuffer.empty()) {
        std::fprintf(stderr, "[FAIL] concurrency: SPSC 2M stress failed (consumed=%llu)\n",
                     static_cast<unsigned long long>(consumedCount));
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyMultiProducerSingleConsumerStress() {
    constexpr std::uint32_t producerCount = 4U;
    constexpr std::uint32_t messagesPerProducer = 300'000U;
    constexpr std::uint64_t totalExpectedMessages =
        static_cast<std::uint64_t>(producerCount) * static_cast<std::uint64_t>(messagesPerProducer);
    MultiProducerSingleConsumerRingBuffer<TaggedProducerMessage> ringBuffer(2048U);

    std::array<std::uint32_t, producerCount> nextExpectedSequence{};
    std::atomic<bool> failed{false};
    std::uint64_t consumedMessages = 0U;

    std::jthread consumer([&]() {
        while (consumedMessages < totalExpectedMessages) {
            TaggedProducerMessage message{};
            if (ringBuffer.tryPop(message)) {
                if (message.producerIdentifier >= producerCount ||
                    message.sequenceNumber != nextExpectedSequence[message.producerIdentifier]) {
                    failed.store(true, std::memory_order_relaxed);
                    return;
                }
                ++nextExpectedSequence[message.producerIdentifier];
                ++consumedMessages;
            }
        }
    });

    {
        std::vector<std::jthread> producers;
        producers.reserve(producerCount);
        for (std::uint32_t producerIndex = 0U; producerIndex < producerCount; ++producerIndex) {
            producers.emplace_back([&, producerIndex]() {
                for (std::uint32_t sequence = 0U; sequence < messagesPerProducer; ++sequence) {
                    const TaggedProducerMessage message{
                        .producerIdentifier = producerIndex,
                        .sequenceNumber = sequence,
                    };
                    while (!ringBuffer.tryPush(message)) {
                        if (failed.load(std::memory_order_relaxed)) {
                            return;
                        }
                    }
                }
            });
        }
    }
    consumer.join();

    if (failed.load(std::memory_order_relaxed) || consumedMessages != totalExpectedMessages || !ringBuffer.empty()) {
        std::fprintf(stderr, "[FAIL] concurrency: MPSC 1.2M stress failed (consumed=%llu/%llu)\n",
                     static_cast<unsigned long long>(consumedMessages),
                     static_cast<unsigned long long>(totalExpectedMessages));
        return false;
    }
    for (std::uint32_t producerIndex = 0U; producerIndex < producerCount; ++producerIndex) {
        if (nextExpectedSequence[producerIndex] != messagesPerProducer) {
            std::fprintf(stderr, "[FAIL] concurrency: MPSC producer %u incomplete (%u/%u)\n", producerIndex,
                         nextExpectedSequence[producerIndex], messagesPerProducer);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyStripedCounterAndObjectPoolStress() {
    CacheLineStripedCounter<> stripedCounter;
    constexpr std::size_t threadCount = 8U;
    constexpr std::uint64_t incrementsPerThread = 250'000U;
    {
        std::vector<std::jthread> workers;
        workers.reserve(threadCount);
        for (std::size_t threadIndex = 0U; threadIndex < threadCount; ++threadIndex) {
            workers.emplace_back([&]() {
                for (std::uint64_t step = 0U; step < incrementsPerThread; ++step) {
                    stripedCounter.increment(1U);
                }
            });
        }
    }
    const std::uint64_t expectedSum = static_cast<std::uint64_t>(threadCount) * incrementsPerThread;
    if (stripedCounter.loadSum() != expectedSum) {
        std::fprintf(stderr, "[FAIL] concurrency: CacheLineStripedCounter sum=%llu expected=%llu\n",
                     static_cast<unsigned long long>(stripedCounter.loadSum()),
                     static_cast<unsigned long long>(expectedSum));
        return false;
    }

    BoundedLockFreeObjectPool<std::uint64_t> pool(16U);
    std::atomic<std::uint64_t> recycledCount{0U};
    {
        std::vector<std::jthread> workers;
        workers.reserve(4U);
        for (std::uint64_t workerIndex = 0U; workerIndex < 4U; ++workerIndex) {
            workers.emplace_back([&, workerIndex]() {
                for (std::uint64_t iteration = 0U; iteration < 50'000U; ++iteration) {
                    auto object = pool.tryAcquire();
                    if (object) {
                        recycledCount.fetch_add(1U, std::memory_order_relaxed);
                    } else {
                        object = std::make_unique<std::uint64_t>(workerIndex);
                    }
                    *object = iteration;
                    pool.release(std::move(object));
                }
            });
        }
    }
    if (recycledCount.load(std::memory_order_relaxed) == 0U) {
        std::fprintf(stderr, "[FAIL] concurrency: BoundedLockFreeObjectPool recycled zero objects\n");
        return false;
    }
    return true;
}

} // namespace

namespace detail {

bool checkConcurrencyLayoutAndRingBufferStress() {
    return verifyCacheLineAlignmentAtRuntime() && verifyEdgeCasesMoveOnlyAndExceptionSafety() &&
           verifySingleProducerSingleConsumerStress() && verifyMultiProducerSingleConsumerStress() &&
           verifyStripedCounterAndObjectPoolStress();
}

} // namespace detail

bool checkConcurrency() {
    const bool stressPassed = detail::checkConcurrencyLayoutAndRingBufferStress();
    const bool benchmarkPassed = detail::checkConcurrencyContentionBenchmarks();
    const bool qualityOfServiceAndAutosavePassed = detail::checkConcurrencyQualityOfServiceAndAutosave();
    return stressPassed && benchmarkPassed && qualityOfServiceAndAutosavePassed;
}

} // namespace derivean::engine::test
