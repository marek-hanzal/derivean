#include "slot-map/fn/SlotCapacityGrowth.hpp"
#include "slot-map/schema/LeastRecentlyUsedSlotMap.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::slotMap;

struct ThrowingAssignPayload {
    int value = 0;
    bool* throwOnAssign = nullptr;

    ThrowingAssignPayload() = default;

    ThrowingAssignPayload(int inputValue, bool* throwFlag) noexcept : value(inputValue), throwOnAssign(throwFlag) {
    }

    ThrowingAssignPayload(const ThrowingAssignPayload&) = default;
    ThrowingAssignPayload(ThrowingAssignPayload&&) noexcept = default;
    ~ThrowingAssignPayload() = default;

    // Copy-assignment throws on demand so std::move fallback exercises LeastRecentlyUsedSlotMap::erase rollback
    // without violating performance-noexcept-move-constructor.
    ThrowingAssignPayload& operator=(const ThrowingAssignPayload& other) {
        if (this == &other) {
            return *this;
        }
        if (throwOnAssign != nullptr && *throwOnAssign) {
            throw std::runtime_error("Injected assignment failure");
        }
        value = other.value;
        throwOnAssign = other.throwOnAssign;
        return *this;
    }
};

[[nodiscard]] bool verifyGeometricCapacityGrowthAndVacantLookup() {
    struct GrowthTag {};

    SlotMap<std::uint32_t, GrowthTag> unreservedSlotMap;
    LeastRecentlyUsedSlotMap<std::uint32_t, GrowthTag> unreservedLeastRecentlyUsed;

    std::vector<SlotHandle<GrowthTag>> slotHandles;
    std::vector<SlotHandle<GrowthTag>> recencyHandles;
    slotHandles.reserve(2048U);
    recencyHandles.reserve(2048U);
    for (std::uint32_t index = 0U; index < 2049U; ++index) {
        slotHandles.push_back(unreservedSlotMap.insert(index));
        recencyHandles.push_back(unreservedLeastRecentlyUsed.insertMostRecentlyUsed(index));
    }

    // After crossing power-of-two boundary (2049), geometric growth must leave headroom rather than exact size.
    if (!(unreservedSlotMap.capacity() > unreservedSlotMap.size()) ||
        !(unreservedLeastRecentlyUsed.capacity() > unreservedLeastRecentlyUsed.size()) ||
        !(unreservedLeastRecentlyUsed.recencyLinkCapacity() > unreservedLeastRecentlyUsed.slotCount())) {
        std::fprintf(stderr, "[FAIL] slotMap: geometric capacity growth check failed\n");
        return false;
    }

    // Reusing free-list slots must not grow recencyLinks_ capacity or return live handles for vacant slots.
    const std::size_t linkCapacityBeforeReuse = unreservedLeastRecentlyUsed.recencyLinkCapacity();
    const SlotHandle<GrowthTag> erasedHandle = slotHandles[5U];
    if (!unreservedSlotMap.erase(erasedHandle) ||
        unreservedSlotMap.handleForSlotIndex(erasedHandle.slotIndex).isValid()) {
        std::fprintf(stderr, "[FAIL] slotMap: handleForSlotIndex on vacant slot failed\n");
        return false;
    }
    if (!unreservedLeastRecentlyUsed.erase(recencyHandles[5U])) {
        return false;
    }
    static_cast<void>(unreservedLeastRecentlyUsed.insertMostRecentlyUsed(99999U));
    if (unreservedLeastRecentlyUsed.recencyLinkCapacity() != linkCapacityBeforeReuse) {
        std::fprintf(stderr, "[FAIL] slotMap: free-list reuse unexpectedly grew recencyLinks_\n");
        return false;
    }

    // Overflow-safe boundary check for computeGeometricSlotCapacity near maximum capacity.
    constexpr std::size_t ceiling = 100U;
    if (computeGeometricSlotCapacity(0U, 1U, ceiling) != 8U ||
        computeGeometricSlotCapacity(60U, 61U, ceiling) != 100U ||
        computeGeometricSlotCapacity(100U, 120U, ceiling) != 100U) {
        std::fprintf(stderr, "[FAIL] slotMap: computeGeometricSlotCapacity boundary check failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyLeastRecentlyUsedEdgeCasesAndEraseExceptionSafety() {
    struct EdgeTag {};

    LeastRecentlyUsedSlotMap<int, EdgeTag> singleCache;
    const auto onlyHandle = singleCache.insertMostRecentlyUsed(42);
    if (!singleCache.touchMostRecentlyUsed(onlyHandle) || singleCache.touchMostRecentlyUsed(SlotHandle<EdgeTag>{}) ||
        singleCache.mostRecentlyUsedHandle() != onlyHandle || singleCache.leastRecentlyUsedHandle() != onlyHandle ||
        !singleCache.erase(onlyHandle) || !singleCache.empty() || singleCache.mostRecentlyUsedHandle().isValid() ||
        singleCache.leastRecentlyUsedHandle().isValid() || singleCache.touchMostRecentlyUsed(onlyHandle)) {
        std::fprintf(stderr, "[FAIL] slotMap: single-element LRU edge case failed\n");
        return false;
    }

    const auto handleOne = singleCache.insertMostRecentlyUsed(1);
    const auto handleTwo = singleCache.insertMostRecentlyUsed(2);
    const auto handleThree = singleCache.insertMostRecentlyUsed(3);
    // Erase head (handleThree), then erase tail (handleOne), leaving handleTwo as both head and tail.
    if (!singleCache.erase(handleThree) || singleCache.mostRecentlyUsedHandle() != handleTwo ||
        singleCache.leastRecentlyUsedHandle() != handleOne || !singleCache.erase(handleOne) ||
        singleCache.mostRecentlyUsedHandle() != handleTwo || singleCache.leastRecentlyUsedHandle() != handleTwo) {
        std::fprintf(stderr, "[FAIL] slotMap: head/tail LRU erasure failed\n");
        return false;
    }

    // Throwing assignment during LeastRecentlyUsedSlotMap::erase must leave recency links intact.
    struct ThrowTag {};

    LeastRecentlyUsedSlotMap<ThrowingAssignPayload, ThrowTag> throwingCache;
    bool armThrow = false;
    const auto firstHandle = throwingCache.emplaceMostRecentlyUsed(10, &armThrow);
    const auto secondHandle = throwingCache.emplaceMostRecentlyUsed(20, &armThrow);
    armThrow = true;
    bool caughtMoveThrow = false;
    try {
        static_cast<void>(throwingCache.erase(firstHandle));
    } catch (const std::runtime_error&) {
        caughtMoveThrow = true;
    }
    armThrow = false;
    if (!caughtMoveThrow || throwingCache.size() != 2U || throwingCache.mostRecentlyUsedHandle() != secondHandle ||
        throwingCache.leastRecentlyUsedHandle() != firstHandle || !throwingCache.erase(firstHandle) ||
        throwingCache.size() != 1U || throwingCache.mostRecentlyUsedHandle() != secondHandle ||
        throwingCache.leastRecentlyUsedHandle() != secondHandle) {
        std::fprintf(stderr, "[FAIL] slotMap: LeastRecentlyUsedSlotMap::erase exception safety failed\n");
        return false;
    }
    return true;
}

} // namespace

[[nodiscard]] bool checkSlotMapGrowthAndEdgeCases() {
    return verifyGeometricCapacityGrowthAndVacantLookup() && verifyLeastRecentlyUsedEdgeCasesAndEraseExceptionSafety();
}

} // namespace derivean::engine::test
