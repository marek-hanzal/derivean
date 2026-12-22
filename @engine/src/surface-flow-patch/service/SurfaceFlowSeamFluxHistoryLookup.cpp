#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include "surface-flow-patch/fn/InspectSeamFluxHistoryPage.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

SurfaceFlowSeamFluxView SurfaceFlowSeamFluxHistory::buildEntryView(const SeamFluxHistoryPage& page,
                                                                   const SeamFluxHistoryEntry& entry,
                                                                   std::uint64_t canonicalSubstepIndex) noexcept {
    if (entry.isExplicitZero) {
        return SurfaceFlowSeamFluxView{
            .canonicalSubstepIndex = canonicalSubstepIndex,
            .edgeSlotCount = entry.edgeSlotCount,
            .isExplicitZero = true,
        };
    }
    const std::size_t slotCount = entry.edgeSlotCount;
    const std::size_t baseOffset = entry.payloadDoubleOffset;
    if (baseOffset + 4U * slotCount > page.payloadDoubles.size()) {
        return SurfaceFlowSeamFluxView{};
    }
    const double* basePointer = page.payloadDoubles.data() + baseOffset;
    return SurfaceFlowSeamFluxView{
        .canonicalSubstepIndex = canonicalSubstepIndex,
        .edgeSlotCount = entry.edgeSlotCount,
        .isExplicitZero = false,
        .edgeVolumeFluxesCubicMeters = std::span<const double>(basePointer, slotCount),
        .edgeMassFluxesKilograms = std::span<const double>(basePointer + slotCount, slotCount),
        .edgeBulkEnthalpyFluxesJoules = std::span<const double>(basePointer + 2U * slotCount, slotCount),
        .edgeSkinEnthalpyFluxesJoules = std::span<const double>(basePointer + 3U * slotCount, slotCount),
    };
}

std::size_t SurfaceFlowSeamFluxHistory::findFirstPageNotEndingBefore(
    std::uint64_t canonicalSubstepIndex) const noexcept {
    std::size_t lowPage = 0U;
    std::size_t highPage = pageCount();
    while (lowPage < highPage) {
        const std::size_t middlePage = lowPage + (highPage - lowPage) / 2U;
        if (pageAt(middlePage)->lastCanonicalSubstepIndex < canonicalSubstepIndex) {
            lowPage = middlePage + 1U;
        } else {
            highPage = middlePage;
        }
    }
    return lowPage;
}

SurfaceFlowSeamFluxView SurfaceFlowSeamFluxHistory::viewAtLogicalIndex(std::size_t logicalIndex) const noexcept {
    if (logicalIndex >= logicalSubstepCount_) {
        return SurfaceFlowSeamFluxView{};
    }
    const SeamFluxHistoryPage* targetPage = nullptr;
    std::uint64_t offsetInPage = 0U;
    const std::uint64_t sealedTotal =
        sealedPages_.empty() ? 0U : (sealedPagePrefixLogicalCounts_.back() + sealedPages_.back()->logicalSubstepCount);
    if (logicalIndex < sealedTotal) {
        const auto upper = std::ranges::upper_bound(sealedPagePrefixLogicalCounts_, logicalIndex);
        const std::size_t pageIndex = static_cast<std::size_t>(upper - sealedPagePrefixLogicalCounts_.begin()) - 1U;
        targetPage = sealedPages_[pageIndex].get();
        offsetInPage = static_cast<std::uint64_t>(logicalIndex) - sealedPagePrefixLogicalCounts_[pageIndex];
    } else if (activeTailPage_) {
        targetPage = activeTailPage_.get();
        offsetInPage = static_cast<std::uint64_t>(logicalIndex) - sealedTotal;
    }
    if (targetPage == nullptr) {
        return SurfaceFlowSeamFluxView{};
    }
    for (const auto& entry : targetPage->entries) {
        const std::uint64_t spanCount = entry.substepSpanCount();
        if (offsetInPage < spanCount) {
            return buildEntryView(*targetPage, entry, entry.firstCanonicalSubstepIndex + offsetInPage);
        }
        offsetInPage -= spanCount;
    }
    return SurfaceFlowSeamFluxView{};
}

SurfaceFlowSeamFluxView SurfaceFlowSeamFluxHistory::findSubstep(std::uint64_t canonicalSubstepIndex,
                                                                std::size_t* logicalIndexOut) const noexcept {
    const std::size_t totalPages = pageCount();
    if (totalPages == 0U || canonicalSubstepIndex == 0U) {
        return SurfaceFlowSeamFluxView{};
    }
    const std::size_t lowPage = findFirstPageNotEndingBefore(canonicalSubstepIndex);
    if (lowPage >= totalPages) {
        return SurfaceFlowSeamFluxView{};
    }
    const SeamFluxHistoryPage* page = pageAt(lowPage);
    const std::size_t entryIndex = findSeamFluxEntryIndexInPage(*page, canonicalSubstepIndex);
    if (entryIndex >= page->entries.size()) {
        return SurfaceFlowSeamFluxView{};
    }
    const SeamFluxHistoryEntry& entry = page->entries[entryIndex];
    if (canonicalSubstepIndex < entry.firstCanonicalSubstepIndex ||
        canonicalSubstepIndex > entry.lastCanonicalSubstepIndex) {
        return SurfaceFlowSeamFluxView{};
    }
    if (logicalIndexOut != nullptr) {
        std::size_t logicalIndex = pageStartLogicalIndex(lowPage);
        for (std::size_t priorIndex = 0U; priorIndex < entryIndex; ++priorIndex) {
            logicalIndex += static_cast<std::size_t>(page->entries[priorIndex].substepSpanCount());
        }
        logicalIndex += static_cast<std::size_t>(canonicalSubstepIndex - entry.firstCanonicalSubstepIndex);
        *logicalIndexOut = logicalIndex;
    }
    return buildEntryView(*page, entry, canonicalSubstepIndex);
}

SurfaceFlowSeamFluxView SurfaceFlowSeamFluxHistory::lookupSubstepWithCursor(
    std::uint64_t canonicalSubstepIndex, simulation::history::HistoryConsumerCursor& cursor) const noexcept {
    const std::size_t totalCount = size();
    if (totalCount == 0U || canonicalSubstepIndex == 0U) {
        return SurfaceFlowSeamFluxView{};
    }
    if (cursor.nextRecordIndex < totalCount) {
        const SurfaceFlowSeamFluxView current = viewAtLogicalIndex(cursor.nextRecordIndex);
        if (current.canonicalSubstepIndex == canonicalSubstepIndex) {
            ++cursor.nextRecordIndex;
            cursor.lastConsumedSubstep = canonicalSubstepIndex;
            return current;
        }
        if (cursor.nextRecordIndex > 0U) {
            const SurfaceFlowSeamFluxView previous = viewAtLogicalIndex(cursor.nextRecordIndex - 1U);
            if (previous.canonicalSubstepIndex == canonicalSubstepIndex) {
                return previous;
            }
        }
        if (current.canonicalSubstepIndex < canonicalSubstepIndex && cursor.nextRecordIndex + 1U < totalCount) {
            const SurfaceFlowSeamFluxView next = viewAtLogicalIndex(cursor.nextRecordIndex + 1U);
            if (next.canonicalSubstepIndex == canonicalSubstepIndex) {
                cursor.nextRecordIndex += 2U;
                cursor.lastConsumedSubstep = canonicalSubstepIndex;
                return next;
            }
        }
    } else if (cursor.nextRecordIndex == totalCount) {
        const SurfaceFlowSeamFluxView tail = viewAtLogicalIndex(totalCount - 1U);
        if (tail.canonicalSubstepIndex == canonicalSubstepIndex) {
            return tail;
        }
    }

    std::size_t locatedLogicalIndex = 0U;
    const SurfaceFlowSeamFluxView located = findSubstep(canonicalSubstepIndex, &locatedLogicalIndex);
    if (located.valid()) {
        cursor.nextRecordIndex = locatedLogicalIndex + 1U;
        cursor.lastConsumedSubstep = canonicalSubstepIndex;
    }
    return located;
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::verifyExistingZeroInterval(
    std::uint64_t firstCanonicalSubstepIndex, std::uint64_t lastCanonicalSubstepIndex,
    std::uint32_t edgeSlotCount) const {
    const std::size_t totalPages = pageCount();
    std::uint64_t expectedSubstep = firstCanonicalSubstepIndex;
    const std::size_t lowPage = findFirstPageNotEndingBefore(expectedSubstep);
    for (std::size_t pageIndex = lowPage; pageIndex < totalPages && expectedSubstep <= lastCanonicalSubstepIndex;
         ++pageIndex) {
        const SeamFluxHistoryPage* page = pageAt(pageIndex);
        const std::size_t startEntry =
            (pageIndex == lowPage) ? findSeamFluxEntryIndexInPage(*page, expectedSubstep) : 0U;
        for (std::size_t entryIndex = startEntry;
             entryIndex < page->entries.size() && expectedSubstep <= lastCanonicalSubstepIndex; ++entryIndex) {
            const SeamFluxHistoryEntry& entry = page->entries[entryIndex];
            if (expectedSubstep < entry.firstCanonicalSubstepIndex) {
                return std::unexpected(std::format(
                    "Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                    expectedSubstep, lastCanonicalSubstep()));
            }
            if (!entry.isExplicitZero || entry.edgeSlotCount != edgeSlotCount) {
                return std::unexpected(
                    std::format("Conflicting surface-flow seam flux record at canonical substep {}", expectedSubstep));
            }
            expectedSubstep = std::min(lastCanonicalSubstepIndex, entry.lastCanonicalSubstepIndex) + 1U;
        }
    }
    if (expectedSubstep <= lastCanonicalSubstepIndex) {
        return std::unexpected(
            std::format("Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                        expectedSubstep, lastCanonicalSubstep()));
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
