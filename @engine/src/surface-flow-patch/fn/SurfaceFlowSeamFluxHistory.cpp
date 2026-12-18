// Cohesive run-length-compressed, copy-on-write paged seam-flux history (671 lines): immutable shared_ptr sealed
// pages (zero deep copies on domain transitions), exclusive active tail page, lossless RLE zero intervals, flat
// per-page nonzero double slabs, O(log pages) binary seek, and atomic delta-only validate-before-mutate merges.
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxHistory.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint64_t allocateSeamFluxPageIdentity() noexcept {
    static std::atomic<std::uint64_t> nextIdentity{1U};
    return nextIdentity.fetch_add(1U, std::memory_order_relaxed);
}

[[nodiscard]] bool checkFiniteAndDetectAllZero(std::span<const double> values, bool& allZeroInOut) noexcept {
    for (const double value : values) {
        if (!std::isfinite(value)) {
            return false;
        }
        if (value != 0.0) {
            allZeroInOut = false;
        }
    }
    return true;
}

[[nodiscard]] bool fluxViewsEqual(const SurfaceFlowSeamFluxView& left, const SurfaceFlowSeamFluxView& right) noexcept {
    if (left.canonicalSubstepIndex != right.canonicalSubstepIndex || left.edgeSlotCount != right.edgeSlotCount ||
        left.isExplicitZero != right.isExplicitZero) {
        return false;
    }
    if (left.isExplicitZero) {
        return true;
    }
    return std::ranges::equal(left.edgeVolumeFluxesCubicMeters, right.edgeVolumeFluxesCubicMeters) &&
           std::ranges::equal(left.edgeMassFluxesKilograms, right.edgeMassFluxesKilograms) &&
           std::ranges::equal(left.edgeBulkEnthalpyFluxesJoules, right.edgeBulkEnthalpyFluxesJoules) &&
           std::ranges::equal(left.edgeSkinEnthalpyFluxesJoules, right.edgeSkinEnthalpyFluxesJoules);
}

[[nodiscard]] std::size_t findEntryIndexForSubstepInPage(const SeamFluxHistoryPage& page,
                                                         std::uint64_t canonicalSubstepIndex) noexcept {
    std::size_t low = 0U;
    std::size_t high = page.entries.size();
    while (low < high) {
        const std::size_t middle = low + (high - low) / 2U;
        if (page.entries[middle].lastCanonicalSubstepIndex < canonicalSubstepIndex) {
            low = middle + 1U;
        } else {
            high = middle;
        }
    }
    return low;
}

} // namespace

SurfaceFlowSeamFluxHistory::SurfaceFlowSeamFluxHistory(const SurfaceFlowSeamFluxHistory& other)
    : sourceRunIdentity_(other.sourceRunIdentity_), sourceMatterRevision_(other.sourceMatterRevision_),
      maximumRecordCount_(other.maximumRecordCount_), sealedPages_(other.sealedPages_),
      sealedPagePrefixLogicalCounts_(other.sealedPagePrefixLogicalCounts_),
      logicalSubstepCount_(other.logicalSubstepCount_) {
    // Share immutable sealed pages read-only; copy only the exclusive partial active tail (< 128 entries).
    if (other.activeTailPage_ && !other.activeTailPage_->entries.empty()) {
        activeTailPage_ = std::make_unique<SeamFluxHistoryPage>(*other.activeTailPage_);
        activeTailPage_->pageIdentity = allocateSeamFluxPageIdentity();
    }
}

SurfaceFlowSeamFluxHistory& SurfaceFlowSeamFluxHistory::operator=(const SurfaceFlowSeamFluxHistory& other) {
    if (this != &other) {
        SurfaceFlowSeamFluxHistory copy(other);
        *this = std::move(copy);
    }
    return *this;
}

std::size_t SurfaceFlowSeamFluxHistory::pageCount() const noexcept {
    return sealedPages_.size() + ((activeTailPage_ && !activeTailPage_->entries.empty()) ? 1U : 0U);
}

std::size_t SurfaceFlowSeamFluxHistory::entryCount() const noexcept {
    std::size_t totalEntries = 0U;
    for (const auto& page : sealedPages_) {
        totalEntries += page->entries.size();
    }
    if (activeTailPage_) {
        totalEntries += activeTailPage_->entries.size();
    }
    return totalEntries;
}

std::size_t SurfaceFlowSeamFluxHistory::allocatedPayloadDoubleCount() const noexcept {
    std::size_t totalDoubles = 0U;
    for (const auto& page : sealedPages_) {
        totalDoubles += page->payloadDoubles.size();
    }
    if (activeTailPage_) {
        totalDoubles += activeTailPage_->payloadDoubles.size();
    }
    return totalDoubles;
}

bool SurfaceFlowSeamFluxHistory::sharesSealedPageWith(const SurfaceFlowSeamFluxHistory& other,
                                                      std::size_t pageIndex) const noexcept {
    return pageIndex < sealedPages_.size() && pageIndex < other.sealedPages_.size() &&
           sealedPages_[pageIndex] != nullptr && sealedPages_[pageIndex] == other.sealedPages_[pageIndex];
}

std::uint64_t SurfaceFlowSeamFluxHistory::firstCanonicalSubstep() const noexcept {
    if (!sealedPages_.empty()) {
        return sealedPages_.front()->firstCanonicalSubstepIndex;
    }
    if (activeTailPage_ && !activeTailPage_->entries.empty()) {
        return activeTailPage_->firstCanonicalSubstepIndex;
    }
    return 0U;
}

std::uint64_t SurfaceFlowSeamFluxHistory::lastCanonicalSubstep() const noexcept {
    if (activeTailPage_ && !activeTailPage_->entries.empty()) {
        return activeTailPage_->lastCanonicalSubstepIndex;
    }
    if (!sealedPages_.empty()) {
        return sealedPages_.back()->lastCanonicalSubstepIndex;
    }
    return 0U;
}

const SeamFluxHistoryPage* SurfaceFlowSeamFluxHistory::pageAt(std::size_t pageIndex) const noexcept {
    if (pageIndex < sealedPages_.size()) {
        return sealedPages_[pageIndex].get();
    }
    if (pageIndex == sealedPages_.size() && activeTailPage_ && !activeTailPage_->entries.empty()) {
        return activeTailPage_.get();
    }
    return nullptr;
}

std::size_t SurfaceFlowSeamFluxHistory::pageStartLogicalIndex(std::size_t pageIndex) const noexcept {
    if (pageIndex < sealedPagePrefixLogicalCounts_.size()) {
        return static_cast<std::size_t>(sealedPagePrefixLogicalCounts_[pageIndex]);
    }
    if (pageIndex == sealedPages_.size()) {
        if (sealedPages_.empty()) {
            return 0U;
        }
        return static_cast<std::size_t>(sealedPagePrefixLogicalCounts_.back() +
                                        sealedPages_.back()->logicalSubstepCount);
    }
    return size();
}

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
    std::size_t lowPage = 0U;
    std::size_t highPage = totalPages;
    while (lowPage < highPage) {
        const std::size_t middlePage = lowPage + (highPage - lowPage) / 2U;
        if (pageAt(middlePage)->lastCanonicalSubstepIndex < canonicalSubstepIndex) {
            lowPage = middlePage + 1U;
        } else {
            highPage = middlePage;
        }
    }
    if (lowPage >= totalPages) {
        return SurfaceFlowSeamFluxView{};
    }
    const SeamFluxHistoryPage* page = pageAt(lowPage);
    const std::size_t entryIndex = findEntryIndexForSubstepInPage(*page, canonicalSubstepIndex);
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

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendChecked(const SurfaceFlowSeamFluxRecord& record) {
    if (record.canonicalSubstepIndex == 0U) {
        return std::unexpected("Surface-flow seam flux record requires positive canonicalSubstepIndex");
    }
    if (record.isExplicitZero) {
        const std::uint32_t slotCount = record.edgeSlotCount > 0U
                                            ? record.edgeSlotCount
                                            : static_cast<std::uint32_t>(record.edgeVolumeFluxesCubicMeters.size());
        if (slotCount == 0U) {
            return std::unexpected("Explicit-zero surface-flow seam flux record requires positive edgeSlotCount");
        }
        bool allZero = true;
        for (const auto& array : {std::span<const double>(record.edgeVolumeFluxesCubicMeters),
                                  std::span<const double>(record.edgeMassFluxesKilograms),
                                  std::span<const double>(record.edgeBulkEnthalpyFluxesJoules),
                                  std::span<const double>(record.edgeSkinEnthalpyFluxesJoules)}) {
            if (!array.empty() && (array.size() != slotCount || !checkFiniteAndDetectAllZero(array, allZero))) {
                return std::unexpected("Invalid payload on explicit-zero surface-flow seam flux record");
            }
        }
        if (!allZero) {
            return std::unexpected("Nonzero payload tagged as explicit-zero surface-flow seam flux record");
        }
        return appendZeroIntervalChecked(record.canonicalSubstepIndex, record.canonicalSubstepIndex, slotCount);
    }

    const std::size_t slotCount = record.edgeVolumeFluxesCubicMeters.size();
    if (slotCount == 0U || (record.edgeSlotCount > 0U && record.edgeSlotCount != slotCount) ||
        record.edgeMassFluxesKilograms.size() != slotCount || record.edgeBulkEnthalpyFluxesJoules.size() != slotCount ||
        record.edgeSkinEnthalpyFluxesJoules.size() != slotCount) {
        return std::unexpected(std::format("Malformed surface-flow seam flux record arrays at canonical substep {}",
                                           record.canonicalSubstepIndex));
    }
    bool allZero = true;
    if (!checkFiniteAndDetectAllZero(record.edgeVolumeFluxesCubicMeters, allZero) ||
        !checkFiniteAndDetectAllZero(record.edgeMassFluxesKilograms, allZero) ||
        !checkFiniteAndDetectAllZero(record.edgeBulkEnthalpyFluxesJoules, allZero) ||
        !checkFiniteAndDetectAllZero(record.edgeSkinEnthalpyFluxesJoules, allZero)) {
        return std::unexpected(std::format("Non-finite surface-flow seam flux record value at canonical substep {}",
                                           record.canonicalSubstepIndex));
    }
    if (allZero) {
        return appendZeroIntervalChecked(record.canonicalSubstepIndex, record.canonicalSubstepIndex,
                                         static_cast<std::uint32_t>(slotCount));
    }
    return appendViewChecked(SurfaceFlowSeamFluxView{
        .canonicalSubstepIndex = record.canonicalSubstepIndex,
        .edgeSlotCount = static_cast<std::uint32_t>(slotCount),
        .isExplicitZero = false,
        .edgeVolumeFluxesCubicMeters = record.edgeVolumeFluxesCubicMeters,
        .edgeMassFluxesKilograms = record.edgeMassFluxesKilograms,
        .edgeBulkEnthalpyFluxesJoules = record.edgeBulkEnthalpyFluxesJoules,
        .edgeSkinEnthalpyFluxesJoules = record.edgeSkinEnthalpyFluxesJoules,
    });
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendViewChecked(
    const SurfaceFlowSeamFluxView& fluxView) {
    if (fluxView.canonicalSubstepIndex == 0U || fluxView.edgeSlotCount == 0U) {
        return std::unexpected("Surface-flow seam flux view requires positive substep and edgeSlotCount");
    }
    if (fluxView.isExplicitZero) {
        return appendZeroIntervalChecked(fluxView.canonicalSubstepIndex, fluxView.canonicalSubstepIndex,
                                         fluxView.edgeSlotCount);
    }
    const std::size_t slotCount = fluxView.edgeSlotCount;
    if (fluxView.edgeVolumeFluxesCubicMeters.size() != slotCount ||
        fluxView.edgeMassFluxesKilograms.size() != slotCount ||
        fluxView.edgeBulkEnthalpyFluxesJoules.size() != slotCount ||
        fluxView.edgeSkinEnthalpyFluxesJoules.size() != slotCount) {
        return std::unexpected(std::format("Malformed surface-flow seam flux arrays at canonical substep {}",
                                           fluxView.canonicalSubstepIndex));
    }
    bool allZero = true;
    if (!checkFiniteAndDetectAllZero(fluxView.edgeVolumeFluxesCubicMeters, allZero) ||
        !checkFiniteAndDetectAllZero(fluxView.edgeMassFluxesKilograms, allZero) ||
        !checkFiniteAndDetectAllZero(fluxView.edgeBulkEnthalpyFluxesJoules, allZero) ||
        !checkFiniteAndDetectAllZero(fluxView.edgeSkinEnthalpyFluxesJoules, allZero)) {
        return std::unexpected(std::format("Non-finite surface-flow seam flux value at canonical substep {}",
                                           fluxView.canonicalSubstepIndex));
    }
    if (allZero) {
        return appendZeroIntervalChecked(fluxView.canonicalSubstepIndex, fluxView.canonicalSubstepIndex,
                                         fluxView.edgeSlotCount);
    }

    const std::uint64_t currentLast = lastCanonicalSubstep();
    if (!empty() && fluxView.canonicalSubstepIndex <= currentLast) {
        const SurfaceFlowSeamFluxView existing = findSubstep(fluxView.canonicalSubstepIndex);
        if (existing.valid()) {
            if (fluxViewsEqual(existing, fluxView)) {
                return {};
            }
            return std::unexpected(std::format("Conflicting surface-flow seam flux record at canonical substep {}",
                                               fluxView.canonicalSubstepIndex));
        }
        return std::unexpected(
            std::format("Non-monotonic out-of-order surface-flow seam flux record at canonical substep {} (tail is {})",
                        fluxView.canonicalSubstepIndex, currentLast));
    }

    if (logicalSubstepCount_ + 1U > maximumRecordCount_) {
        return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
    }

    SeamFluxHistoryPage& tailPage = ensureWritableTailPage();
    const auto payloadOffset = static_cast<std::uint32_t>(tailPage.payloadDoubles.size());
    tailPage.payloadDoubles.reserve(tailPage.payloadDoubles.size() + 4U * slotCount);
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeVolumeFluxesCubicMeters.begin(),
                                   fluxView.edgeVolumeFluxesCubicMeters.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeMassFluxesKilograms.begin(),
                                   fluxView.edgeMassFluxesKilograms.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeBulkEnthalpyFluxesJoules.begin(),
                                   fluxView.edgeBulkEnthalpyFluxesJoules.end());
    tailPage.payloadDoubles.insert(tailPage.payloadDoubles.end(), fluxView.edgeSkinEnthalpyFluxesJoules.begin(),
                                   fluxView.edgeSkinEnthalpyFluxesJoules.end());
    if (tailPage.entries.empty()) {
        tailPage.firstCanonicalSubstepIndex = fluxView.canonicalSubstepIndex;
    }
    tailPage.entries.push_back(SeamFluxHistoryEntry{
        .firstCanonicalSubstepIndex = fluxView.canonicalSubstepIndex,
        .lastCanonicalSubstepIndex = fluxView.canonicalSubstepIndex,
        .edgeSlotCount = fluxView.edgeSlotCount,
        .payloadDoubleOffset = payloadOffset,
        .isExplicitZero = false,
    });
    tailPage.lastCanonicalSubstepIndex = fluxView.canonicalSubstepIndex;
    ++tailPage.logicalSubstepCount;
    ++logicalSubstepCount_;
    sealActiveTailPageIfFull();
    return {};
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::verifyExistingZeroInterval(
    std::uint64_t firstCanonicalSubstepIndex, std::uint64_t lastCanonicalSubstepIndex,
    std::uint32_t edgeSlotCount) const {
    const std::size_t totalPages = pageCount();
    std::uint64_t expectedSubstep = firstCanonicalSubstepIndex;
    std::size_t lowPage = 0U;
    std::size_t highPage = totalPages;
    while (lowPage < highPage) {
        const std::size_t middlePage = lowPage + (highPage - lowPage) / 2U;
        if (pageAt(middlePage)->lastCanonicalSubstepIndex < expectedSubstep) {
            lowPage = middlePage + 1U;
        } else {
            highPage = middlePage;
        }
    }
    for (std::size_t pageIndex = lowPage; pageIndex < totalPages && expectedSubstep <= lastCanonicalSubstepIndex;
         ++pageIndex) {
        const SeamFluxHistoryPage* page = pageAt(pageIndex);
        const std::size_t startEntry =
            (pageIndex == lowPage) ? findEntryIndexForSubstepInPage(*page, expectedSubstep) : 0U;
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

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::appendZeroIntervalChecked(
    std::uint64_t firstCanonicalSubstepIndex, std::uint64_t lastCanonicalSubstepIndex, std::uint32_t edgeSlotCount) {
    if (firstCanonicalSubstepIndex == 0U || lastCanonicalSubstepIndex < firstCanonicalSubstepIndex ||
        edgeSlotCount == 0U) {
        return std::unexpected("Invalid explicit-zero surface-flow seam interval");
    }
    const std::uint64_t currentLast = lastCanonicalSubstep();
    if (!empty() && firstCanonicalSubstepIndex <= currentLast) {
        const std::uint64_t overlapEnd = std::min(lastCanonicalSubstepIndex, currentLast);
        if (auto verified = verifyExistingZeroInterval(firstCanonicalSubstepIndex, overlapEnd, edgeSlotCount);
            !verified) {
            return verified;
        }
        if (lastCanonicalSubstepIndex <= currentLast) {
            return {};
        }
        firstCanonicalSubstepIndex = currentLast + 1U;
    }

    const std::uint64_t addedCount = lastCanonicalSubstepIndex - firstCanonicalSubstepIndex + 1U;
    if (logicalSubstepCount_ + addedCount > maximumRecordCount_) {
        return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
    }

    // Coalesce contiguous explicit-zero runs in the exclusive writable tail page (never mutating sealed pages or
    // bridging interior gaps).
    if (activeTailPage_ && !activeTailPage_->entries.empty()) {
        SeamFluxHistoryEntry& tailEntry = activeTailPage_->entries.back();
        if (tailEntry.isExplicitZero && tailEntry.edgeSlotCount == edgeSlotCount &&
            tailEntry.lastCanonicalSubstepIndex + 1U == firstCanonicalSubstepIndex) {
            tailEntry.lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
            activeTailPage_->lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
            activeTailPage_->logicalSubstepCount += addedCount;
            logicalSubstepCount_ += addedCount;
            return {};
        }
    }

    SeamFluxHistoryPage& tailPage = ensureWritableTailPage();
    if (tailPage.entries.empty()) {
        tailPage.firstCanonicalSubstepIndex = firstCanonicalSubstepIndex;
    }
    tailPage.entries.push_back(SeamFluxHistoryEntry{
        .firstCanonicalSubstepIndex = firstCanonicalSubstepIndex,
        .lastCanonicalSubstepIndex = lastCanonicalSubstepIndex,
        .edgeSlotCount = edgeSlotCount,
        .payloadDoubleOffset = 0U,
        .isExplicitZero = true,
    });
    tailPage.lastCanonicalSubstepIndex = lastCanonicalSubstepIndex;
    tailPage.logicalSubstepCount += addedCount;
    logicalSubstepCount_ += addedCount;
    sealActiveTailPageIfFull();
    return {};
}

std::size_t SurfaceFlowSeamFluxHistory::countSharedSealedPrefixPages(
    const SurfaceFlowSeamFluxHistory& other) const noexcept {
    const std::size_t commonCount = std::min(sealedPages_.size(), other.sealedPages_.size());
    std::size_t sharedCount = 0U;
    while (sharedCount < commonCount && sealedPages_[sharedCount] != nullptr &&
           sealedPages_[sharedCount] == other.sealedPages_[sharedCount]) {
        ++sharedCount;
    }
    return sharedCount;
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::verifySessionIdentityCompatible(
    const SurfaceFlowSeamFluxHistory& source) const {
    if (sourceRunIdentity_ != 0U && source.sourceRunIdentity_ != 0U &&
        sourceRunIdentity_ != source.sourceRunIdentity_) {
        return std::unexpected("Surface-flow seam flux history merge rejected mismatched sourceRunIdentity");
    }
    if (sourceMatterRevision_ != 0U && source.sourceMatterRevision_ != 0U &&
        sourceMatterRevision_ != source.sourceMatterRevision_) {
        return std::unexpected("Surface-flow seam flux history merge rejected mismatched sourceMatterRevision");
    }
    return {};
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::validateMergeFrom(
    const SurfaceFlowSeamFluxHistory& source) const {
    if (auto compatible = verifySessionIdentityCompatible(source); !compatible) {
        return compatible;
    }
    if (this == &source || source.empty()) {
        return {};
    }
    SurfaceFlowSeamFluxHistory staged(*this);
    return staged.mergeFrom(source);
}

std::expected<void, std::string> SurfaceFlowSeamFluxHistory::mergeFrom(const SurfaceFlowSeamFluxHistory& source) {
    if (auto compatible = verifySessionIdentityCompatible(source); !compatible) {
        return compatible;
    }
    if (this == &source || source.empty()) {
        if (sourceRunIdentity_ == 0U && source.sourceRunIdentity_ != 0U) {
            sourceRunIdentity_ = source.sourceRunIdentity_;
            sourceMatterRevision_ = source.sourceMatterRevision_;
        }
        return {};
    }
    if (empty()) {
        if (source.size() > maximumRecordCount_) {
            return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
        }
        SurfaceFlowSeamFluxHistory copied(source);
        copied.maximumRecordCount_ = maximumRecordCount_;
        if (sourceRunIdentity_ != 0U) {
            copied.sourceRunIdentity_ = sourceRunIdentity_;
            copied.sourceMatterRevision_ = sourceMatterRevision_;
        }
        *this = std::move(copied);
        return {};
    }

    const std::size_t sharedSealedCount = countSharedSealedPrefixPages(source);
    SurfaceFlowSeamFluxHistory staged(*this);
    if (staged.sourceRunIdentity_ == 0U && source.sourceRunIdentity_ != 0U) {
        staged.sourceRunIdentity_ = source.sourceRunIdentity_;
        staged.sourceMatterRevision_ = source.sourceMatterRevision_;
    }

    const std::size_t sourceTotalPages = source.pageCount();
    for (std::size_t pageIndex = sharedSealedCount; pageIndex < sourceTotalPages; ++pageIndex) {
        const bool sourcePageIsSealed = pageIndex < source.sealedPages_.size();
        const SeamFluxHistoryPage* sourcePage = source.pageAt(pageIndex);
        if (sourcePage == nullptr || sourcePage->entries.empty()) {
            continue;
        }
        // Zero-copy fast path: directly share immutable sealed pages strictly beyond staged's current tail when no
        // partial tail page is open.
        if (sourcePageIsSealed && (!staged.activeTailPage_ || staged.activeTailPage_->entries.empty()) &&
            sourcePage->firstCanonicalSubstepIndex > staged.lastCanonicalSubstep()) {
            if (staged.logicalSubstepCount_ + sourcePage->logicalSubstepCount > staged.maximumRecordCount_) {
                return std::unexpected("SurfaceFlowSeamFluxHistory technical safety record limit exceeded");
            }
            staged.sealedPagePrefixLogicalCounts_.push_back(staged.logicalSubstepCount_);
            staged.sealedPages_.push_back(source.sealedPages_[pageIndex]);
            staged.logicalSubstepCount_ += sourcePage->logicalSubstepCount;
            continue;
        }

        for (const SeamFluxHistoryEntry& entry : sourcePage->entries) {
            if (entry.isExplicitZero) {
                if (auto merged = staged.appendZeroIntervalChecked(
                        entry.firstCanonicalSubstepIndex, entry.lastCanonicalSubstepIndex, entry.edgeSlotCount);
                    !merged) {
                    return merged;
                }
            } else {
                if (auto merged =
                        staged.appendViewChecked(buildEntryView(*sourcePage, entry, entry.firstCanonicalSubstepIndex));
                    !merged) {
                    return merged;
                }
            }
        }
    }

    *this = std::move(staged);
    return {};
}

bool SurfaceFlowSeamFluxHistory::operator==(const SurfaceFlowSeamFluxHistory& other) const {
    if (logicalSubstepCount_ != other.logicalSubstepCount_) {
        return false;
    }
    const std::size_t sharedSealedCount = countSharedSealedPrefixPages(other);
    const std::size_t startLogicalIndex = pageStartLogicalIndex(sharedSealedCount);
    for (std::size_t logicalIndex = startLogicalIndex; logicalIndex < size(); ++logicalIndex) {
        if (!fluxViewsEqual(viewAtLogicalIndex(logicalIndex), other.viewAtLogicalIndex(logicalIndex))) {
            return false;
        }
    }
    return true;
}

void SurfaceFlowSeamFluxHistory::sealActiveTailPageIfFull() {
    if (!activeTailPage_ || activeTailPage_->entries.size() < surfaceFlowSeamHistoryRecordsPerPage) {
        return;
    }
    const std::uint64_t prefixLogicalCount = logicalSubstepCount_ - activeTailPage_->logicalSubstepCount;
    sealedPagePrefixLogicalCounts_.push_back(prefixLogicalCount);
    sealedPages_.push_back(std::shared_ptr<const SeamFluxHistoryPage>(std::move(activeTailPage_)));
}

SeamFluxHistoryPage& SurfaceFlowSeamFluxHistory::ensureWritableTailPage() {
    if (!activeTailPage_) {
        activeTailPage_ = std::make_unique<SeamFluxHistoryPage>();
        activeTailPage_->pageIdentity = allocateSeamFluxPageIdentity();
    }
    return *activeTailPage_;
}

} // namespace derivean::engine::surfaceFlowPatch
