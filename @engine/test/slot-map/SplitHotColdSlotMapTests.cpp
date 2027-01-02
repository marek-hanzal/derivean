// Cohesive SplitHotColdSlotMap and LeastRecentlyUsedSplitSlotMap unit contract checks (453 lines): verifies
// generational ABA protection, swap-and-pop hot/cold lockstep sync, exception safety, LRU oracle parity, and
// production hot-struct byte-size invariants.
#include "jolt/schema/JoltBodyPoolColdMetadata.hpp"
#include "jolt/schema/JoltBodyPoolHotEntry.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/service/InternalMesoscaleTileCacheStore.hpp"
#include "slot-map/schema/LeastRecentlyUsedSplitSlotMap.hpp"
#include "slot-map/schema/SplitHotColdSlotMap.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::slotMap;

struct SplitSampleTag {};

using SplitSampleHandle = SlotHandle<SplitSampleTag>;

struct MoveOnlyHotValue {
    std::uint64_t key = 0U;
    std::uint32_t priority = 0U;
    bool active = true;

    explicit MoveOnlyHotValue(std::uint64_t inputKey, std::uint32_t inputPriority = 0U, bool inputActive = true,
                              bool shouldThrow = false)
        : key(inputKey), priority(inputPriority), active(inputActive) {
        if (shouldThrow) {
            throw std::runtime_error("Injected hot constructor failure");
        }
    }

    MoveOnlyHotValue(const MoveOnlyHotValue&) = delete;
    MoveOnlyHotValue& operator=(const MoveOnlyHotValue&) = delete;
    MoveOnlyHotValue(MoveOnlyHotValue&&) noexcept = default;
    MoveOnlyHotValue& operator=(MoveOnlyHotValue&&) noexcept = default;
};

struct MoveOnlyColdValue {
    std::string diagnosticLabel{};
    std::uint64_t provenanceChecksum = 0U;

    explicit MoveOnlyColdValue(std::string inputLabel, std::uint64_t inputChecksum, bool shouldThrow = false)
        : diagnosticLabel(std::move(inputLabel)), provenanceChecksum(inputChecksum) {
        if (shouldThrow) {
            throw std::runtime_error("Injected cold constructor failure");
        }
    }

    MoveOnlyColdValue(const MoveOnlyColdValue&) = delete;
    MoveOnlyColdValue& operator=(const MoveOnlyColdValue&) = delete;
    MoveOnlyColdValue(MoveOnlyColdValue&&) noexcept = default;
    MoveOnlyColdValue& operator=(MoveOnlyColdValue&&) noexcept = default;
};

struct ThrowingColdAssignPayload {
    std::uint64_t value = 0U;
    bool* throwOnAssign = nullptr;

    ThrowingColdAssignPayload() = default;

    ThrowingColdAssignPayload(std::uint64_t inputValue, bool* throwFlag) noexcept
        : value(inputValue), throwOnAssign(throwFlag) {
    }

    ThrowingColdAssignPayload(const ThrowingColdAssignPayload&) = default;
    ThrowingColdAssignPayload(ThrowingColdAssignPayload&&) noexcept = default;
    ~ThrowingColdAssignPayload() = default;

    ThrowingColdAssignPayload& operator=(const ThrowingColdAssignPayload& other) {
        if (this == &other) {
            return *this;
        }
        if (throwOnAssign != nullptr && *throwOnAssign) {
            throw std::runtime_error("Injected cold assignment failure");
        }
        value = other.value;
        throwOnAssign = other.throwOnAssign;
        return *this;
    }
};

struct ThrowingHotAssignPayload {
    std::uint64_t value = 0U;
    bool* throwOnAssign = nullptr;

    ThrowingHotAssignPayload() = default;

    ThrowingHotAssignPayload(std::uint64_t inputValue, bool* throwFlag) noexcept
        : value(inputValue), throwOnAssign(throwFlag) {
    }

    ThrowingHotAssignPayload(const ThrowingHotAssignPayload&) = default;
    ThrowingHotAssignPayload(ThrowingHotAssignPayload&&) noexcept = default;
    ~ThrowingHotAssignPayload() = default;

    ThrowingHotAssignPayload& operator=(const ThrowingHotAssignPayload& other) {
        if (this == &other) {
            return *this;
        }
        if (throwOnAssign != nullptr && *throwOnAssign) {
            throw std::runtime_error("Injected hot assignment failure");
        }
        value = other.value;
        throwOnAssign = other.throwOnAssign;
        return *this;
    }
};

[[nodiscard]] bool verifySplitHotColdGenerationalSafetyAndLockstepSync() {
    SplitHotColdSlotMap<MoveOnlyHotValue, MoveOnlyColdValue, SplitSampleTag> splitPool;
    splitPool.reserve(8U);

    const SplitSampleHandle firstHandle =
        splitPool.emplace(MoveOnlyHotValue(10U, 1U, true), MoveOnlyColdValue("first-tile", 101U));
    const SplitSampleHandle secondHandle =
        splitPool.emplace(MoveOnlyHotValue(20U, 2U, true), MoveOnlyColdValue("second-tile", 202U));
    const SplitSampleHandle thirdHandle =
        splitPool.emplace(MoveOnlyHotValue(30U, 3U, false), MoveOnlyColdValue("third-tile", 303U));

    if (splitPool.size() != 3U || splitPool.hotSpan().size() != 3U || splitPool.coldSpan().size() != 3U ||
        splitPool.findHot(secondHandle)->key != 20U ||
        splitPool.findCold(secondHandle)->diagnosticLabel != "second-tile") {
        std::fprintf(stderr, "[FAIL] splitSlotMap: basic emplace/findHot/findCold failed\n");
        return false;
    }

    // Swap-and-pop middle element: thirdHandle moves into dense index 1 in BOTH hot and cold arrays.
    const auto extractedSecond = splitPool.eraseAndExtract(secondHandle);
    if (!extractedSecond.has_value() || extractedSecond->hot.key != 20U ||
        extractedSecond->cold.provenanceChecksum != 202U || splitPool.size() != 2U ||
        splitPool.contains(secondHandle) || splitPool.findHot(secondHandle) != nullptr ||
        splitPool.findCold(secondHandle) != nullptr || splitPool.erase(secondHandle)) {
        std::fprintf(stderr, "[FAIL] splitSlotMap: eraseAndExtract middle element failed\n");
        return false;
    }
    if (splitPool.denseIndexOf(thirdHandle) != 1U || splitPool.handleAtDenseIndex(1U) != thirdHandle ||
        splitPool.hotAtDenseIndex(1U).key != 30U || splitPool.coldAtDenseIndex(1U).diagnosticLabel != "third-tile" ||
        splitPool.findHot(thirdHandle)->key != 30U || splitPool.findCold(thirdHandle)->provenanceChecksum != 303U) {
        std::fprintf(stderr, "[FAIL] splitSlotMap: hot/cold swap-and-pop lockstep sync failed\n");
        return false;
    }

    // ABA protection: slot reuse bumps generation and rejects stale handles across hot and cold lookups.
    const SplitSampleHandle reusedHandle =
        splitPool.emplace(MoveOnlyHotValue(40U, 4U, true), MoveOnlyColdValue("reused-tile", 404U));
    if (reusedHandle.slotIndex != secondHandle.slotIndex || reusedHandle.generation == secondHandle.generation ||
        splitPool.contains(secondHandle) || splitPool.findHot(secondHandle) != nullptr ||
        splitPool.findCold(secondHandle) != nullptr || !splitPool.contains(reusedHandle) ||
        splitPool.findHot(reusedHandle)->key != 40U ||
        splitPool.findCold(reusedHandle)->diagnosticLabel != "reused-tile") {
        std::fprintf(stderr, "[FAIL] splitSlotMap: ABA generation bump check failed\n");
        return false;
    }

    // Strong exception safety on both hot and cold constructor failure.
    const std::size_t sizeBeforeThrow = splitPool.size();
    const std::size_t slotCountBeforeThrow = splitPool.slotCount();
    bool caughtHotThrow = false;
    try {
        static_cast<void>(
            splitPool.emplace(MoveOnlyHotValue(999U, 9U, true, true), MoveOnlyColdValue("never-committed", 999U)));
    } catch (const std::runtime_error&) {
        caughtHotThrow = true;
    }
    bool caughtColdThrow = false;
    try {
        static_cast<void>(
            splitPool.emplace(MoveOnlyHotValue(888U, 8U, true), MoveOnlyColdValue("cold-boom", 888U, true)));
    } catch (const std::runtime_error&) {
        caughtColdThrow = true;
    }
    if (!caughtHotThrow || !caughtColdThrow || splitPool.size() != sizeBeforeThrow ||
        splitPool.hotSpan().size() != splitPool.coldSpan().size() || splitPool.slotCount() != slotCountBeforeThrow ||
        splitPool.findCold(firstHandle)->provenanceChecksum != 101U ||
        splitPool.findCold(reusedHandle)->provenanceChecksum != 404U) {
        std::fprintf(stderr, "[FAIL] splitSlotMap: strong exception safety failed\n");
        return false;
    }

    // Strong exception safety when cold move-assignment throws during swap-and-pop erase.
    struct ColdThrowTag {};

    SplitHotColdSlotMap<std::uint64_t, ThrowingColdAssignPayload, ColdThrowTag> coldThrowPool;
    bool armColdThrow = false;
    const auto firstThrowHandle = coldThrowPool.emplace(1U, ThrowingColdAssignPayload{100U, &armColdThrow});
    const auto secondThrowHandle = coldThrowPool.emplace(2U, ThrowingColdAssignPayload{200U, &armColdThrow});
    armColdThrow = true;
    bool caughtColdAssignThrow = false;
    try {
        static_cast<void>(coldThrowPool.erase(firstThrowHandle));
    } catch (const std::runtime_error&) {
        caughtColdAssignThrow = true;
    }
    armColdThrow = false;
    if (!caughtColdAssignThrow || coldThrowPool.size() != 2U || coldThrowPool.hotSpan().size() != 2U ||
        coldThrowPool.coldSpan().size() != 2U || *coldThrowPool.findHot(firstThrowHandle) != 1U ||
        coldThrowPool.findCold(secondThrowHandle)->value != 200U || !coldThrowPool.erase(firstThrowHandle) ||
        coldThrowPool.size() != 1U || *coldThrowPool.findHot(secondThrowHandle) != 2U ||
        coldThrowPool.findCold(secondThrowHandle)->value != 200U) {
        std::fprintf(stderr, "[FAIL] splitSlotMap: throwing cold assignment rollback failed\n");
        return false;
    }

    // Length invariant when BOTH HotValueType and ColdValueType have throwing move-assignment during erase.
    struct BothThrowTag {};

    using BothThrowPool = SplitHotColdSlotMap<ThrowingHotAssignPayload, ThrowingColdAssignPayload, BothThrowTag>;
    static_assert(!noexcept(std::declval<BothThrowPool&>().erase(std::declval<SlotHandle<BothThrowTag>>())));
    static_assert(noexcept(
        std::declval<SplitHotColdSlotMap<MoveOnlyHotValue, MoveOnlyColdValue, SplitSampleTag>&>().eraseAndExtract(
            std::declval<SplitSampleHandle>())));
    {
        BothThrowPool bothThrowPool;
        bool armHotThrow = false;
        bool armColdThrowBoth = false;
        const auto firstHandleBoth = bothThrowPool.emplace(ThrowingHotAssignPayload{10U, &armHotThrow},
                                                           ThrowingColdAssignPayload{1000U, &armColdThrowBoth});
        const auto secondHandleBoth = bothThrowPool.emplace(ThrowingHotAssignPayload{20U, &armHotThrow},
                                                            ThrowingColdAssignPayload{2000U, &armColdThrowBoth});
        armColdThrowBoth = true;
        bool caughtColdBoth = false;
        try {
            static_cast<void>(bothThrowPool.erase(firstHandleBoth));
        } catch (const std::runtime_error&) {
            caughtColdBoth = true;
        }
        armColdThrowBoth = false;
        if (!caughtColdBoth || bothThrowPool.hotSpan().size() != bothThrowPool.coldSpan().size() ||
            bothThrowPool.size() != 2U) {
            std::fprintf(stderr, "[FAIL] splitSlotMap: dual-throwing erase desynced on cold throw\n");
            return false;
        }
        armHotThrow = true;
        bool caughtHotBoth = false;
        try {
            static_cast<void>(bothThrowPool.erase(firstHandleBoth));
        } catch (const std::runtime_error&) {
            caughtHotBoth = true;
        }
        armHotThrow = false;
        if (!caughtHotBoth || bothThrowPool.hotSpan().size() != bothThrowPool.coldSpan().size() ||
            bothThrowPool.size() != 2U || !bothThrowPool.erase(firstHandleBoth) || bothThrowPool.size() != 1U ||
            bothThrowPool.findHot(secondHandleBoth)->value != 20U) {
            std::fprintf(stderr, "[FAIL] splitSlotMap: dual-throwing erase desynced on hot throw\n");
            return false;
        }
    }

    // Length invariant on eraseAndExtract when cold swap-and-pop assignment throws (both nothrow-hot and throwing-hot).
    struct ColdExtractThrowTag {};

    using ColdExtractThrowPool = SplitHotColdSlotMap<std::uint64_t, ThrowingColdAssignPayload, ColdExtractThrowTag>;
    static_assert(!noexcept(
        std::declval<ColdExtractThrowPool&>().eraseAndExtract(std::declval<SlotHandle<ColdExtractThrowTag>>())));
    {
        ColdExtractThrowPool extractPool;
        bool armExtractAssign = false;
        const auto firstExtractHandle = extractPool.emplace(11U, ThrowingColdAssignPayload{110U, &armExtractAssign});
        const auto secondExtractHandle = extractPool.emplace(22U, ThrowingColdAssignPayload{220U, &armExtractAssign});

        armExtractAssign = true;
        bool caughtExtractAssign = false;
        try {
            static_cast<void>(extractPool.eraseAndExtract(firstExtractHandle));
        } catch (const std::runtime_error&) {
            caughtExtractAssign = true;
        }
        armExtractAssign = false;
        if (!caughtExtractAssign || extractPool.hotSpan().size() != extractPool.coldSpan().size() ||
            extractPool.size() != 2U || !extractPool.erase(firstExtractHandle) || extractPool.size() != 1U ||
            extractPool.coldSpan().size() != 1U || *extractPool.findHot(secondExtractHandle) != 22U ||
            extractPool.findCold(secondExtractHandle)->value != 220U) {
            std::fprintf(stderr, "[FAIL] splitSlotMap: eraseAndExtract desynced on cold swap-and-pop throw\n");
            return false;
        }
    }
    {
        BothThrowPool dualExtractPool;
        bool armDualHot = false;
        bool armDualCold = false;
        const auto firstDualHandle = dualExtractPool.emplace(ThrowingHotAssignPayload{31U, &armDualHot},
                                                             ThrowingColdAssignPayload{310U, &armDualCold});
        const auto secondDualHandle = dualExtractPool.emplace(ThrowingHotAssignPayload{42U, &armDualHot},
                                                              ThrowingColdAssignPayload{420U, &armDualCold});
        armDualHot = true;
        bool caughtDualHotExtract = false;
        try {
            static_cast<void>(dualExtractPool.eraseAndExtract(firstDualHandle));
        } catch (const std::runtime_error&) {
            caughtDualHotExtract = true;
        }
        armDualHot = false;
        if (!caughtDualHotExtract || dualExtractPool.hotSpan().size() != dualExtractPool.coldSpan().size() ||
            dualExtractPool.size() != 2U || !dualExtractPool.erase(firstDualHandle) || dualExtractPool.size() != 1U ||
            dualExtractPool.findHot(secondDualHandle)->value != 42U) {
            std::fprintf(stderr, "[FAIL] splitSlotMap: dual-throwing eraseAndExtract desynced on hot throw\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyRandomizedOracleAndLeastRecentlyUsedSplitParity() {
    struct OracleHot {
        std::uint64_t hotChecksum = 0U;
        bool pinned = false;
    };

    struct OracleCold {
        std::uint64_t coldChecksum = 0U;
        std::uint32_t metadataRevision = 0U;
    };

    struct OracleTag {};

    LeastRecentlyUsedSplitSlotMap<OracleHot, OracleCold, OracleTag> splitCache;
    std::map<std::uint64_t, std::pair<std::uint64_t, std::uint64_t>> oracleByPackedHandle;
    std::vector<SlotHandle<OracleTag>> liveHandles;
    std::vector<SlotHandle<OracleTag>> retiredHandles;

    std::uint64_t state = 0xD1B5'4A32'D192'ED03ULL;
    const auto nextPseudoRandom = [&]() noexcept -> std::uint64_t {
        state ^= state >> 12U;
        state ^= state << 25U;
        state ^= state >> 27U;
        return state * 0x2545'F491'4F6C'DD1DULL;
    };

    for (std::uint32_t step = 0U; step < 2000U; ++step) {
        const std::uint64_t roll = nextPseudoRandom() % 100U;
        if (roll < 50U || liveHandles.empty()) {
            const std::uint64_t hotChecksum = nextPseudoRandom();
            const std::uint64_t coldChecksum = nextPseudoRandom();
            const bool pinned = (hotChecksum & 3U) == 0U;
            const auto handle =
                splitCache.emplaceMostRecentlyUsed(OracleHot{.hotChecksum = hotChecksum, .pinned = pinned},
                                                   OracleCold{.coldChecksum = coldChecksum, .metadataRevision = step});
            oracleByPackedHandle.emplace(handle.toPackedUnsigned64(), std::pair{hotChecksum, coldChecksum});
            liveHandles.push_back(handle);
        } else if (roll < 70U) {
            const std::size_t touchIndex = static_cast<std::size_t>(nextPseudoRandom() % liveHandles.size());
            const auto touchedHandle = liveHandles[touchIndex];
            if (!splitCache.touchMostRecentlyUsed(touchedHandle) ||
                splitCache.mostRecentlyUsedHandle() != touchedHandle) {
                std::fprintf(stderr, "[FAIL] splitSlotMap: touchMostRecentlyUsed parity failed\n");
                return false;
            }
        } else if (roll < 93U) {
            const std::size_t victimIndex = static_cast<std::size_t>(nextPseudoRandom() % liveHandles.size());
            const auto victim = liveHandles[victimIndex];
            liveHandles[victimIndex] = liveHandles.back();
            liveHandles.pop_back();
            if (!splitCache.erase(victim)) {
                return false;
            }
            oracleByPackedHandle.erase(victim.toPackedUnsigned64());
            retiredHandles.push_back(victim);
        } else {
            splitCache.clear();
            retiredHandles.insert(retiredHandles.end(), liveHandles.begin(), liveHandles.end());
            liveHandles.clear();
            oracleByPackedHandle.clear();
        }

        if (splitCache.size() != oracleByPackedHandle.size() || splitCache.hotSpan().size() != splitCache.size() ||
            splitCache.coldSpan().size() != splitCache.size()) {
            return false;
        }
        std::uint64_t linearHotSum = 0U;
        std::uint64_t linearColdSum = 0U;
        for (std::size_t denseIndex = 0U; denseIndex < splitCache.size(); ++denseIndex) {
            linearHotSum += splitCache.hotAtDenseIndex(denseIndex).hotChecksum;
            linearColdSum += splitCache.coldAtDenseIndex(denseIndex).coldChecksum;
        }
        std::uint64_t oracleHotSum = 0U;
        std::uint64_t oracleColdSum = 0U;
        for (const auto& [packed, expectedPair] : oracleByPackedHandle) {
            const auto handle = SlotHandle<OracleTag>::fromPackedUnsigned64(packed);
            const OracleHot* hotPointer = splitCache.findHot(handle);
            const OracleCold* coldPointer = splitCache.findCold(handle);
            if (hotPointer == nullptr || coldPointer == nullptr || hotPointer->hotChecksum != expectedPair.first ||
                coldPointer->coldChecksum != expectedPair.second) {
                return false;
            }
            oracleHotSum += expectedPair.first;
            oracleColdSum += expectedPair.second;
        }
        if (linearHotSum != oracleHotSum || linearColdSum != oracleColdSum) {
            return false;
        }
    }
    for (const auto stale : retiredHandles) {
        if (splitCache.contains(stale) || splitCache.findHot(stale) != nullptr ||
            splitCache.findCold(stale) != nullptr) {
            std::fprintf(stderr, "[FAIL] splitSlotMap: stale handle resurrected\n");
            return false;
        }
    }

    // Explicit LRU ordering, hot-predicate victim search, and oldest-to-newest hot visitation check.
    splitCache.clear();
    const auto first = splitCache.emplaceMostRecentlyUsed(OracleHot{1U, false}, OracleCold{10U, 1U});
    const auto second = splitCache.emplaceMostRecentlyUsed(OracleHot{2U, true}, OracleCold{20U, 2U});
    const auto third = splitCache.emplaceMostRecentlyUsed(OracleHot{3U, false}, OracleCold{30U, 3U});
    if (!splitCache.touchMostRecentlyUsed(first) || splitCache.mostRecentlyUsedHandle() != first ||
        splitCache.leastRecentlyUsedHandle() != second) {
        return false;
    }
    const auto victim = splitCache.findLeastRecentlyUsedHandleMatchingHot([](const OracleHot& hotEntry) noexcept {
        return !hotEntry.pinned;
    });
    if (victim != third) {
        return false;
    }
    std::vector<std::uint64_t> visitedOrder{};
    splitCache.forEachHotFromLeastRecentlyUsed([&](SlotHandle<OracleTag>, const OracleHot& hotEntry) {
        visitedOrder.push_back(hotEntry.hotChecksum);
    });
    return visitedOrder.size() == 3U && visitedOrder[0U] == 2U && visitedOrder[1U] == 3U && visitedOrder[2U] == 1U;
}

[[nodiscard]] bool verifyEngineSplitStructLayoutContracts() {
    using RegionalStore =
        regionalLandscape::detail::SingleFlightLruTileStore<regionalLandscape::RegionalLandscapeTileData>;
    static_assert(sizeof(jolt::JoltBodyPoolHotEntry) <= 16U);
    static_assert(sizeof(RegionalStore::ActiveTileHotEntry) == 16U);
    static_assert(sizeof(stratifiedContinuum::StratifiedMatterVolumeTileCache::ResidentTileSlotHot) == 32U);
    static_assert(sizeof(stratifiedContinuum::StratifiedMatterVolumeTileCache::ArchivedTileSlotHot) == 16U);
    return sizeof(jolt::JoltBodyPoolHotEntry) < sizeof(jolt::JoltBodyPoolColdMetadata) &&
           sizeof(RegionalStore::ActiveTileHotEntry) < sizeof(RegionalStore::ActiveTileColdEntry) &&
           sizeof(stratifiedContinuum::StratifiedMatterVolumeTileCache::ArchivedTileSlotHot) <
               sizeof(stratifiedContinuum::ArchivedStratifiedMatterVolumeTile);
}

} // namespace

[[nodiscard]] bool checkSplitHotColdSlotMap() {
    return verifySplitHotColdGenerationalSafetyAndLockstepSync() &&
           verifyRandomizedOracleAndLeastRecentlyUsedSplitParity() && verifyEngineSplitStructLayoutContracts();
}

} // namespace derivean::engine::test
