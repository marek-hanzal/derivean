// Cohesive frame-arena unit test suite (271 lines): verifies power-of-two alignment, overflow-proof arithmetic,
// checkpoint/generation rewind, PMR and zero-virtual STL allocator adapters, overflow fallback, and flat set hashing.
#include "frame-arena/FrameArenaTests.hpp"

#include "frame-arena/constant/FrameArenaConstants.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/fn/FrameArenaAlignment.hpp"
#include "frame-arena/service/FrameArenaMemoryResource.hpp"
#include "frame-arena/service/LinearArenaAllocator.hpp"
#include "frame-arena/service/LinearBumpArena.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <new>
#include <string>
#include <unordered_map>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] bool checkFrameArenaConcurrencyAndHotPathAudit();
[[nodiscard]] bool checkFrameArenaCheckpointOrderRegressions();

namespace {

using namespace derivean::engine::frameArena;

struct alignas(64) OverAlignedVectorElement {
    std::array<double, 8> lanes{};
};

[[nodiscard]] bool checkAlignmentAndOverflowSafety() {
    static_assert(alignof(LinearBumpArena) == frameArenaCacheLineAlignmentBytes);
    static_assert(isPowerOfTwoAlignment(1U) && isPowerOfTwoAlignment(128U) && isPowerOfTwoAlignment(4096U));
    static_assert(!isPowerOfTwoAlignment(0U) && !isPowerOfTwoAlignment(3U) && !isPowerOfTwoAlignment(96U));

    std::size_t alignedOffset = 0U;
    std::size_t nextOffset = 0U;
    if (tryComputeAlignedAllocationOffset(0x1000U, 0U, std::numeric_limits<std::size_t>::max(), 16U, 1024U,
                                          alignedOffset, nextOffset)) {
        std::fprintf(stderr, "[FAIL] frameArena: SIZE_MAX allocation must fail cleanly without wrap\n");
        return false;
    }
    if (tryComputeAlignedAllocationOffset(0x1000U, 0U, 16U, 3U, 1024U, alignedOffset, nextOffset) ||
        tryComputeAlignedAllocationOffset(0x1000U, 0U, 16U, 8192U, 1024U, alignedOffset, nextOffset)) {
        std::fprintf(stderr, "[FAIL] frameArena: invalid alignment must be rejected\n");
        return false;
    }

    LinearBumpArena arena{FrameArenaConfiguration{.capacityBytes = 16U * 1024U, .allowHeapFallbackOnOverflow = false}};
    constexpr std::array<std::size_t, 10U> alignments{1U, 2U, 4U, 8U, 16U, 32U, 64U, 128U, 256U, 4096U};
    for (const std::size_t alignment : alignments) {
        void* pointer = arena.tryAllocateBytes(17U, alignment);
        if (pointer == nullptr) {
            std::fprintf(stderr, "[FAIL] frameArena: allocation failed for alignment %zu\n", alignment);
            return false;
        }
        const auto address = reinterpret_cast<std::uintptr_t>(pointer);
        if ((address & (alignment - 1U)) != 0U || !arena.ownsPointer(pointer)) {
            std::fprintf(stderr, "[FAIL] frameArena: returned pointer not aligned to %zu or not owned\n", alignment);
            return false;
        }
    }

    // Zero-byte allocation must return a valid uniquely owned pointer strictly within slab bounds.
    void* zeroSizedFirst = arena.tryAllocateBytes(0U, 16U);
    void* zeroSizedSecond = arena.tryAllocateBytes(0U, 16U);
    if (zeroSizedFirst == nullptr || zeroSizedSecond == nullptr || zeroSizedFirst == zeroSizedSecond ||
        !arena.ownsPointer(zeroSizedFirst) || !arena.ownsPointer(zeroSizedSecond)) {
        std::fprintf(stderr, "[FAIL] frameArena: zero-byte allocations must remain uniquely owned\n");
        return false;
    }

    // Exact exhaustion boundary and typed span helpers.
    LinearBumpArena smallArena{FrameArenaConfiguration{.capacityBytes = 128U, .allowHeapFallbackOnOverflow = false}};
    const std::span<std::uint64_t> zeroedSpan = smallArena.tryAllocateZeroedSpan<std::uint64_t>(8U);
    if (zeroedSpan.size() != 8U || zeroedSpan[0U] != 0U || zeroedSpan[7U] != 0U) {
        std::fprintf(stderr, "[FAIL] frameArena: tryAllocateZeroedSpan returned invalid span\n");
        return false;
    }
    const std::span<std::uint32_t> filledSpan = smallArena.tryAllocateFilledSpan<std::uint32_t>(16U, 0xCAFEBABEU);
    if (filledSpan.size() != 16U || filledSpan[0U] != 0xCAFEBABEU || filledSpan[15U] != 0xCAFEBABEU) {
        std::fprintf(stderr, "[FAIL] frameArena: tryAllocateFilledSpan returned invalid span\n");
        return false;
    }
    if (smallArena.usedBytes() != 128U || smallArena.tryAllocateBytes(1U, 1U) != nullptr ||
        smallArena.tryAllocateBytes(0U, 1U) != nullptr) {
        std::fprintf(stderr, "[FAIL] frameArena: exhausted slab must return nullptr\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool checkCheckpointsAndResetSemantics() {
    LinearBumpArena arena{4096U};
    static_cast<void>(arena.tryAllocateBytes(128U, 16U));
    const std::size_t baselineUsed = arena.usedBytes();
    const FrameArenaCheckpoint staleCandidate = arena.captureCheckpoint();

    {
        const ScopedFrameArenaCheckpoint outerScope{arena};
        static_cast<void>(arena.tryAllocateBytes(256U, 32U));
        const std::size_t outerUsed = arena.usedBytes();
        {
            const ScopedFrameArenaCheckpoint innerScope{arena};
            static_cast<void>(arena.tryAllocateBytes(512U, 64U));
            if (arena.usedBytes() <= outerUsed) {
                std::fprintf(stderr, "[FAIL] frameArena: inner scope failed to advance offset\n");
                return false;
            }
        }
        if (arena.usedBytes() != outerUsed) {
            std::fprintf(stderr, "[FAIL] frameArena: inner checkpoint did not rewind exactly\n");
            return false;
        }
    }
    if (arena.usedBytes() != baselineUsed) {
        std::fprintf(stderr, "[FAIL] frameArena: outer checkpoint did not rewind exactly\n");
        return false;
    }

    const std::uint64_t generationBeforeReset = arena.statistics().generation;
    arena.reset();
    if (arena.usedBytes() != 0U || arena.statistics().generation != generationBeforeReset + 1U ||
        arena.statistics().resetCount != 1U) {
        std::fprintf(stderr, "[FAIL] frameArena: reset did not clear offset or bump generation\n");
        return false;
    }
    if (arena.rewindToCheckpoint(staleCandidate)) {
        std::fprintf(stderr, "[FAIL] frameArena: stale checkpoint from previous generation must be rejected\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool checkPolymorphicAndStandardLibraryAdapters() {
    LinearBumpArena slabArena{
        FrameArenaConfiguration{.capacityBytes = 32U * 1024U, .allowHeapFallbackOnOverflow = true}};
    FrameArenaMemoryResource memoryResource{slabArena};

    {
        std::pmr::vector<double> values{&memoryResource};
        values.reserve(256U);
        for (std::size_t index = 0U; index < 256U; ++index) {
            values.push_back(static_cast<double>(index) * 1.5);
        }
        std::pmr::unordered_map<std::uint32_t, std::uint32_t> lookup{&memoryResource};
        lookup.reserve(64U);
        for (std::uint32_t key = 0U; key < 64U; ++key) {
            lookup.emplace(key, key * 7U + 3U);
        }
        std::pmr::string label{"frame-arena-pmr-verification-string-exceeding-sso", &memoryResource};
        if (values[255U] != 382.5 || lookup.at(42U) != 297U || label.size() < 32U) {
            std::fprintf(stderr, "[FAIL] frameArena: PMR containers returned corrupted contents\n");
            return false;
        }
    }
    if (slabArena.statistics().overflowFallbackCount != 0U) {
        std::fprintf(stderr, "[FAIL] frameArena: PMR hot path unexpectedly overflowed slab (%llu)\n",
                     static_cast<unsigned long long>(slabArena.statistics().overflowFallbackCount));
        return false;
    }

    // Over-aligned ArenaVector and ArenaString without heap fallback.
    {
        auto alignedItems = makeArenaVector<OverAlignedVectorElement>(slabArena, 32U);
        for (std::size_t index = 0U; index < 32U; ++index) {
            OverAlignedVectorElement item{};
            item.lanes[0U] = static_cast<double>(index);
            alignedItems.push_back(item);
        }
        const auto dataAddress = reinterpret_cast<std::uintptr_t>(alignedItems.data());
        if ((dataAddress & 63U) != 0U || !slabArena.ownsPointer(alignedItems.data())) {
            std::fprintf(stderr, "[FAIL] frameArena: over-aligned ArenaVector not aligned or not slab-owned\n");
            return false;
        }
        ArenaString text = makeArenaString(slabArena, 128U);
        text.append("zero-heap-allocation-scratch-string-for-hot-path-verification");
        if (!slabArena.ownsPointer(text.data()) || slabArena.statistics().overflowFallbackCount != 0U) {
            std::fprintf(stderr, "[FAIL] frameArena: ArenaString unexpectedly fell back to heap\n");
            return false;
        }
    }

    // Tracked overflow fallback must succeed and cleanly free on destruction.
    LinearBumpArena tinyFallbackArena{
        FrameArenaConfiguration{.capacityBytes = 128U, .allowHeapFallbackOnOverflow = true}};
    FrameArenaMemoryResource fallbackResource{tinyFallbackArena};
    {
        auto overflowVector = makeArenaVector<OverAlignedVectorElement>(tinyFallbackArena, 16U);
        overflowVector.resize(16U);
        std::pmr::vector<std::uint64_t> polymorphicOverflow(128U, 99U, &fallbackResource);
        if (overflowVector.size() != 16U || polymorphicOverflow[127U] != 99U) {
            std::fprintf(stderr, "[FAIL] frameArena: overflow fallback containers corrupted\n");
            return false;
        }
    }
    if (tinyFallbackArena.statistics().overflowFallbackCount < 2U ||
        tinyFallbackArena.statistics().overflowFallbackBytes < 1024U) {
        std::fprintf(stderr, "[FAIL] frameArena: overflow fallback telemetry not recorded\n");
        return false;
    }

    // Strict zero-fallback mode must throw std::bad_alloc on exhaustion.
    LinearBumpArena strictArena{FrameArenaConfiguration{.capacityBytes = 64U, .allowHeapFallbackOnOverflow = false}};
    FrameArenaMemoryResource strictResource{strictArena};
    bool threwPolymorphicAllocationFailure = false;
    try {
        std::pmr::vector<std::uint64_t> oversized(64U, 0U, &strictResource);
        static_cast<void>(oversized);
    } catch (const std::bad_alloc&) {
        threwPolymorphicAllocationFailure = true;
    }
    bool threwAllocatorFailure = false;
    try {
        auto oversized = makeArenaVector<std::uint64_t>(strictArena, 64U);
        static_cast<void>(oversized);
    } catch (const std::bad_alloc&) {
        threwAllocatorFailure = true;
    }
    if (!threwPolymorphicAllocationFailure || !threwAllocatorFailure) {
        std::fprintf(stderr, "[FAIL] frameArena: strict mode failed to throw std::bad_alloc on exhaustion\n");
        return false;
    }

    // Flat open-addressed ArenaFlatIdentifierSet verification including growth/rehash.
    slabArena.reset();
    ArenaFlatIdentifierSet identifierSet{slabArena};
    initializeArenaFlatIdentifierSet(identifierSet, 32U);
    for (std::uint32_t identifier = 0U; identifier < 512U; ++identifier) {
        if (!insertArenaFlatIdentifier(identifierSet, identifier * 3U)) {
            std::fprintf(stderr, "[FAIL] frameArena: ArenaFlatIdentifierSet failed fresh insert %u\n", identifier);
            return false;
        }
    }
    if (insertArenaFlatIdentifier(identifierSet, 0U) ||
        insertArenaFlatIdentifier(identifierSet, ArenaFlatIdentifierSet::emptySlotSentinel)) {
        std::fprintf(stderr, "[FAIL] frameArena: ArenaFlatIdentifierSet accepted duplicate or sentinel\n");
        return false;
    }
    for (std::uint32_t identifier = 0U; identifier < 512U; ++identifier) {
        if (!containsArenaFlatIdentifier(identifierSet, identifier * 3U) ||
            containsArenaFlatIdentifier(identifierSet, identifier * 3U + 1U)) {
            std::fprintf(stderr, "[FAIL] frameArena: ArenaFlatIdentifierSet membership mismatch at %u\n", identifier);
            return false;
        }
    }
    if (slabArena.statistics().overflowFallbackCount != 0U) {
        std::fprintf(stderr, "[FAIL] frameArena: ArenaFlatIdentifierSet overflowed 32 KiB slab\n");
        return false;
    }
    return true;
}

} // namespace

bool checkFrameArena() {
    const bool alignmentPassed = checkAlignmentAndOverflowSafety();
    const bool checkpointPassed = checkCheckpointsAndResetSemantics();
    const bool adaptersPassed = checkPolymorphicAndStandardLibraryAdapters();
    const bool concurrencyAndAuditPassed = checkFrameArenaConcurrencyAndHotPathAudit();
    const bool checkpointOrderRegressionsPassed = checkFrameArenaCheckpointOrderRegressions();
    return alignmentPassed && checkpointPassed && adaptersPassed && concurrencyAndAuditPassed &&
           checkpointOrderRegressionsPassed;
}

} // namespace derivean::engine::test
