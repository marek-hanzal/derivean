// Cohesive core SlotMap and LeastRecentlyUsedSlotMap unit contract checks (259 lines): verifies handle encoding,
// swap-and-pop contiguity, stale-handle immunity, exception safety, and randomized oracle parity.
#include "slot-map/SlotMapTests.hpp"

#include "slot-map/fn/SlotGenerationOperations.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotMap.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] bool checkSlotMapGrowthAndEdgeCases();
[[nodiscard]] bool checkSlotMapEngineIntegrations();
[[nodiscard]] bool checkSplitHotColdSlotMap();
[[nodiscard]] bool runHotColdCacheBenchmarks();

namespace {

using namespace derivean::engine::slotMap;

struct SamplePayloadTag {};

using SampleHandle = SlotHandle<SamplePayloadTag>;

struct MoveOnlyPayload {
    std::uint64_t value = 0U;
    bool throwOnConstruct = false;

    explicit MoveOnlyPayload(std::uint64_t inputValue, bool shouldThrow = false)
        : value(inputValue), throwOnConstruct(shouldThrow) {
        if (throwOnConstruct) {
            throw std::runtime_error("Injected constructor failure");
        }
    }

    MoveOnlyPayload(const MoveOnlyPayload&) = delete;
    MoveOnlyPayload& operator=(const MoveOnlyPayload&) = delete;
    MoveOnlyPayload(MoveOnlyPayload&&) noexcept = default;
    MoveOnlyPayload& operator=(MoveOnlyPayload&&) noexcept = default;
};

[[nodiscard]] bool verifyGenerationOperationsAndPackedHandles() {
    const SampleHandle nullHandle{};
    if (!nullHandle.isNull() || nullHandle.isValid() || static_cast<bool>(nullHandle) ||
        nullHandle.toPackedUnsigned64() != 0ULL || !SampleHandle::fromPackedUnsigned64(0ULL).isNull()) {
        std::fprintf(stderr, "[FAIL] slotMap: null handle invariants failed\n");
        return false;
    }

    const SampleHandle zeroSlotHandle{.slotIndex = 0U, .generation = initialOccupiedSlotGeneration};
    const std::uint64_t packedZeroSlot = zeroSlotHandle.toPackedUnsigned64();
    if (packedZeroSlot == 0ULL || SampleHandle::fromPackedUnsigned64(packedZeroSlot) != zeroSlotHandle) {
        std::fprintf(stderr, "[FAIL] slotMap: slotIndex=0 non-zero packed round-trip failed\n");
        return false;
    }

    const SampleHandle forgedEvenHandle{.slotIndex = 0U, .generation = 2U};
    if (forgedEvenHandle.isValid() || isOccupiedSlotGeneration(2U) || !isVacantReusableSlotGeneration(2U)) {
        std::fprintf(stderr, "[FAIL] slotMap: even generation occupancy check failed\n");
        return false;
    }

    if (advanceSlotGenerationOnAcquire(invalidSlotGeneration) != 1U || advanceSlotGenerationOnRelease(1U) != 2U ||
        advanceSlotGenerationOnAcquire(2U) != 3U) {
        std::fprintf(stderr, "[FAIL] slotMap: odd/even generation transition failed\n");
        return false;
    }

    const std::uint32_t saturatedRelease = advanceSlotGenerationOnRelease(std::numeric_limits<std::uint32_t>::max());
    if (!isRetiredSlotGeneration(saturatedRelease) || isOccupiedSlotGeneration(saturatedRelease) ||
        isVacantReusableSlotGeneration(saturatedRelease)) {
        std::fprintf(stderr, "[FAIL] slotMap: generation saturation retirement failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySlotMapContiguityAndStaleHandleImmunity() {
    SlotMap<MoveOnlyPayload, SamplePayloadTag> pool;
    pool.reserve(8U);

    const SampleHandle firstHandle = pool.emplace(100U);
    const SampleHandle secondHandle = pool.emplace(200U);
    const SampleHandle thirdHandle = pool.emplace(300U);
    if (pool.size() != 3U || !pool.contains(firstHandle) || !pool.contains(secondHandle) ||
        !pool.contains(thirdHandle) || pool.find(secondHandle)->value != 200U) {
        std::fprintf(stderr, "[FAIL] slotMap: basic emplace/find failed\n");
        return false;
    }

    // Erase middle element: thirdHandle must swap into dense index 1 while keeping its handle valid.
    const auto extractedSecond = pool.eraseAndExtract(secondHandle);
    if (!extractedSecond.has_value() || extractedSecond->value != 200U || pool.size() != 2U ||
        pool.contains(secondHandle) || pool.find(secondHandle) != nullptr || pool.erase(secondHandle)) {
        std::fprintf(stderr, "[FAIL] slotMap: eraseAndExtract middle element failed\n");
        return false;
    }
    if (!pool.contains(thirdHandle) || pool.find(thirdHandle)->value != 300U || pool.denseIndexOf(thirdHandle) != 1U ||
        pool.handleAtDenseIndex(1U) != thirdHandle) {
        std::fprintf(stderr, "[FAIL] slotMap: swap-and-pop back-pointer update failed\n");
        return false;
    }

    // Reusing the vacated sparse slot must increment generation so the old handle stays rejected.
    const SampleHandle reusedHandle = pool.emplace(400U);
    if (reusedHandle.slotIndex != secondHandle.slotIndex || reusedHandle.generation == secondHandle.generation ||
        pool.contains(secondHandle) || pool.find(secondHandle) != nullptr || !pool.contains(reusedHandle) ||
        pool.find(reusedHandle)->value != 400U) {
        std::fprintf(stderr, "[FAIL] slotMap: stale generation bump check failed\n");
        return false;
    }

    // Strong exception safety: throwing during emplace must leave size, slotCount, and live handles untouched.
    const std::size_t sizeBeforeThrow = pool.size();
    const std::size_t slotsBeforeThrow = pool.slotCount();
    bool caughtFailure = false;
    try {
        static_cast<void>(pool.emplace(999U, true));
    } catch (const std::runtime_error&) {
        caughtFailure = true;
    }
    if (!caughtFailure || pool.size() != sizeBeforeThrow || pool.slotCount() != slotsBeforeThrow ||
        pool.find(firstHandle)->value != 100U || pool.find(reusedHandle)->value != 400U) {
        std::fprintf(stderr, "[FAIL] slotMap: strong exception safety failed\n");
        return false;
    }

    // clear() must invalidate every previously issued handle and allow immediate slot reuse without growth.
    pool.clear();
    if (!pool.empty() || pool.contains(firstHandle) || pool.contains(thirdHandle) || pool.contains(reusedHandle)) {
        std::fprintf(stderr, "[FAIL] slotMap: clear handle invalidation failed\n");
        return false;
    }
    const SampleHandle postClearHandle = pool.emplace(500U);
    if (pool.slotCount() != slotsBeforeThrow || pool.find(postClearHandle)->value != 500U) {
        std::fprintf(stderr, "[FAIL] slotMap: post-clear slot recycling failed\n");
        return false;
    }

    // Randomized deterministic oracle check across 2,000 operations verifying linear contiguous values() parity.
    SlotMap<std::uint64_t, SamplePayloadTag> stressPool;
    std::map<std::uint64_t, std::uint64_t> oracleByPackedHandle;
    std::vector<SampleHandle> liveHandles;
    std::vector<SampleHandle> retiredHandles;
    std::uint64_t state = 0x9E37'79B9'7F4A'7C15ULL;
    const auto nextPseudoRandom = [&]() noexcept -> std::uint64_t {
        state ^= state >> 12U;
        state ^= state << 25U;
        state ^= state >> 27U;
        return state * 0x2545'F491'4F6C'DD1DULL;
    };

    for (std::uint32_t step = 0U; step < 2000U; ++step) {
        const std::uint64_t roll = nextPseudoRandom() % 100U;
        if (roll < 55U || liveHandles.empty()) {
            const std::uint64_t payload = nextPseudoRandom();
            const SampleHandle handle = stressPool.insert(payload);
            oracleByPackedHandle.emplace(handle.toPackedUnsigned64(), payload);
            liveHandles.push_back(handle);
        } else if (roll < 90U) {
            const std::size_t victimIndex = static_cast<std::size_t>(nextPseudoRandom() % liveHandles.size());
            const SampleHandle victim = liveHandles[victimIndex];
            liveHandles[victimIndex] = liveHandles.back();
            liveHandles.pop_back();
            if (!stressPool.erase(victim)) {
                return false;
            }
            oracleByPackedHandle.erase(victim.toPackedUnsigned64());
            retiredHandles.push_back(victim);
        } else {
            stressPool.clear();
            retiredHandles.insert(retiredHandles.end(), liveHandles.begin(), liveHandles.end());
            liveHandles.clear();
            oracleByPackedHandle.clear();
        }
        if (stressPool.size() != oracleByPackedHandle.size()) {
            return false;
        }
        std::uint64_t linearSum = 0U;
        for (const std::uint64_t value : stressPool.values()) {
            linearSum += value;
        }
        std::uint64_t oracleSum = 0U;
        for (const auto& [packed, value] : oracleByPackedHandle) {
            const auto* found = stressPool.find(SampleHandle::fromPackedUnsigned64(packed));
            if (found == nullptr || *found != value) {
                return false;
            }
            oracleSum += value;
        }
        if (linearSum != oracleSum) {
            return false;
        }
    }
    for (const SampleHandle stale : retiredHandles) {
        if (stressPool.contains(stale) || stressPool.find(stale) != nullptr) {
            std::fprintf(stderr, "[FAIL] slotMap: stale handle resurrected during stress test\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyLeastRecentlyUsedSlotMap() {
    struct Entry {
        int identifier = 0;
        bool pinned = false;
    };

    struct EntryTag {};

    LeastRecentlyUsedSlotMap<Entry, EntryTag> cache;
    const auto first = cache.emplaceMostRecentlyUsed(Entry{1, false});
    const auto second = cache.emplaceMostRecentlyUsed(Entry{2, true});
    const auto third = cache.emplaceMostRecentlyUsed(Entry{3, false});
    if (cache.mostRecentlyUsedHandle() != third || cache.leastRecentlyUsedHandle() != first) {
        std::fprintf(stderr, "[FAIL] slotMap: least-recently-used initial ordering failed\n");
        return false;
    }
    if (!cache.touchMostRecentlyUsed(first) || cache.mostRecentlyUsedHandle() != first ||
        cache.leastRecentlyUsedHandle() != second) {
        std::fprintf(stderr, "[FAIL] slotMap: touchMostRecentlyUsed failed\n");
        return false;
    }
    // Oldest unpinned entry must skip pinned 'second' and choose 'third'.
    const auto oldestUnpinned = cache.findLeastRecentlyUsedHandleMatching([](const Entry& entry) noexcept {
        return !entry.pinned;
    });
    if (oldestUnpinned != third) {
        std::fprintf(stderr, "[FAIL] slotMap: predicate victim selection failed\n");
        return false;
    }
    const auto extractedThird = cache.eraseAndExtract(third);
    if (!extractedThird.has_value() || extractedThird->identifier != 3 || cache.size() != 2U ||
        cache.mostRecentlyUsedHandle() != first || cache.leastRecentlyUsedHandle() != second) {
        std::fprintf(stderr, "[FAIL] slotMap: least-recently-used eraseAndExtract failed\n");
        return false;
    }
    cache.clear();
    return cache.empty() && !cache.mostRecentlyUsedHandle().isValid() && !cache.leastRecentlyUsedHandle().isValid() &&
           !cache.contains(first) && !cache.contains(second);
}

} // namespace

bool checkSlotMap() {
    return verifyGenerationOperationsAndPackedHandles() && verifySlotMapContiguityAndStaleHandleImmunity() &&
           verifyLeastRecentlyUsedSlotMap() && checkSlotMapGrowthAndEdgeCases() && checkSlotMapEngineIntegrations() &&
           checkSplitHotColdSlotMap() && runHotColdCacheBenchmarks();
}

} // namespace derivean::engine::test
