#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint64_t allocateSeamFluxPageIdentity() noexcept {
    static std::atomic<std::uint64_t> nextIdentity{1U};
    return nextIdentity.fetch_add(1U, std::memory_order_relaxed);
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
        activeTailPage_->entries.reserve(surfaceFlowSeamHistoryRecordsPerPage);
    }
    return *activeTailPage_;
}

} // namespace derivean::engine::surfaceFlowPatch
