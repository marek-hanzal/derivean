#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include "surface-flow-patch/fn/InspectSeamFluxHistoryPage.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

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
        if (!areSeamFluxViewsEqual(viewAtLogicalIndex(logicalIndex), other.viewAtLogicalIndex(logicalIndex))) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
