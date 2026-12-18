// Cohesive run-length-compressed, copy-on-write paged seam-flux history schema (265 lines): defines immutable shared
// sealed pages, contiguous flat payload storage, exclusive active tail page, and zero-copy ConstIterator views.
#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Compact metadata entry inside one seam-flux history page.
// Nonzero substeps occupy one entry pointing into the page's contiguous payloadDoubles slab; consecutive explicit-zero
// substeps with matching edgeSlotCount compress losslessly into a single [first, last] interval with zero doubles.
struct SeamFluxHistoryEntry {
    std::uint64_t firstCanonicalSubstepIndex = 0U;
    std::uint64_t lastCanonicalSubstepIndex = 0U;
    std::uint32_t edgeSlotCount = 0U;
    std::uint32_t payloadDoubleOffset = 0U;
    bool isExplicitZero = false;

    [[nodiscard]] constexpr std::uint64_t substepSpanCount() const noexcept {
        return (lastCanonicalSubstepIndex >= firstCanonicalSubstepIndex)
                   ? (lastCanonicalSubstepIndex - firstCanonicalSubstepIndex + 1U)
                   : 0U;
    }
};

// One contiguous seam-flux page holding up to surfaceFlowSeamHistoryRecordsPerPage entries and one flat payload slab.
// Sealed pages are strictly immutable and shared read-only via std::shared_ptr<const SeamFluxHistoryPage>.
struct SeamFluxHistoryPage {
    std::uint64_t pageIdentity = 0U;
    std::uint64_t firstCanonicalSubstepIndex = 0U;
    std::uint64_t lastCanonicalSubstepIndex = 0U;
    std::uint64_t logicalSubstepCount = 0U;
    std::vector<SeamFluxHistoryEntry> entries{};
    std::vector<double> payloadDoubles{};
};

// Run-length-compressed, copy-on-write paged seam-flux history channel:
// - Sealed pages are shared read-only across domain snapshots/workers in O(pages) with zero record deep copies.
// - The writable active tail page is exclusively owned per instance (never shared between two writers).
// - Explicit all-zero contiguous substep runs compress losslessly without allocating 4 * 64 * 8 B heap vectors.
// - Nonzero substeps pack all four flux arrays contiguously inside each page's single flat payload slab.
class SurfaceFlowSeamFluxHistory final {
  public:
    class ConstIterator final {
      public:
        using value_type = SurfaceFlowSeamFluxView;
        using difference_type = std::ptrdiff_t;
        using reference = SurfaceFlowSeamFluxView;
        using iterator_category = std::random_access_iterator_tag;

        constexpr ConstIterator() noexcept = default;

        constexpr ConstIterator(const SurfaceFlowSeamFluxHistory* owner, std::size_t logicalIndex) noexcept
            : owner_(owner), logicalIndex_(logicalIndex) {
        }

        [[nodiscard]] SurfaceFlowSeamFluxView operator*() const noexcept {
            return owner_->viewAtLogicalIndex(logicalIndex_);
        }

        [[nodiscard]] SurfaceFlowSeamFluxView operator[](difference_type offset) const noexcept {
            return owner_->viewAtLogicalIndex(
                static_cast<std::size_t>(static_cast<difference_type>(logicalIndex_) + offset));
        }

        ConstIterator& operator++() noexcept {
            ++logicalIndex_;
            return *this;
        }

        ConstIterator operator++(int) noexcept {
            auto copy = *this;
            ++logicalIndex_;
            return copy;
        }

        ConstIterator& operator--() noexcept {
            --logicalIndex_;
            return *this;
        }

        ConstIterator operator--(int) noexcept {
            auto copy = *this;
            --logicalIndex_;
            return copy;
        }

        ConstIterator& operator+=(difference_type offset) noexcept {
            logicalIndex_ = static_cast<std::size_t>(static_cast<difference_type>(logicalIndex_) + offset);
            return *this;
        }

        ConstIterator& operator-=(difference_type offset) noexcept {
            return (*this) += -offset;
        }

        [[nodiscard]] ConstIterator operator+(difference_type offset) const noexcept {
            auto copy = *this;
            copy += offset;
            return copy;
        }

        [[nodiscard]] ConstIterator operator-(difference_type offset) const noexcept {
            auto copy = *this;
            copy -= offset;
            return copy;
        }

        [[nodiscard]] difference_type operator-(const ConstIterator& other) const noexcept {
            return static_cast<difference_type>(logicalIndex_) - static_cast<difference_type>(other.logicalIndex_);
        }

        [[nodiscard]] bool operator==(const ConstIterator& other) const noexcept = default;

        [[nodiscard]] auto operator<=>(const ConstIterator& other) const noexcept {
            return logicalIndex_ <=> other.logicalIndex_;
        }

      private:
        const SurfaceFlowSeamFluxHistory* owner_ = nullptr;
        std::size_t logicalIndex_ = 0U;
    };

    SurfaceFlowSeamFluxHistory() noexcept = default;

    explicit SurfaceFlowSeamFluxHistory(std::size_t maximumRecordCount) noexcept
        : maximumRecordCount_(maximumRecordCount) {
    }

    SurfaceFlowSeamFluxHistory(const SurfaceFlowSeamFluxHistory& other);
    SurfaceFlowSeamFluxHistory& operator=(const SurfaceFlowSeamFluxHistory& other);
    SurfaceFlowSeamFluxHistory(SurfaceFlowSeamFluxHistory&&) noexcept = default;
    SurfaceFlowSeamFluxHistory& operator=(SurfaceFlowSeamFluxHistory&&) noexcept = default;
    ~SurfaceFlowSeamFluxHistory() noexcept = default;

    void setSessionIdentity(std::uint64_t sourceRunIdentity, std::uint64_t sourceMatterRevision) noexcept {
        sourceRunIdentity_ = sourceRunIdentity;
        sourceMatterRevision_ = sourceMatterRevision;
    }

    [[nodiscard]] std::uint64_t sourceRunIdentity() const noexcept {
        return sourceRunIdentity_;
    }

    [[nodiscard]] std::uint64_t sourceMatterRevision() const noexcept {
        return sourceMatterRevision_;
    }

    [[nodiscard]] std::size_t maximumRecordCount() const noexcept {
        return maximumRecordCount_;
    }

    void setMaximumRecordCount(std::size_t maximumRecordCount) noexcept {
        maximumRecordCount_ = maximumRecordCount;
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return static_cast<std::size_t>(logicalSubstepCount_);
    }

    [[nodiscard]] std::size_t publishedCount() const noexcept {
        return static_cast<std::size_t>(logicalSubstepCount_);
    }

    [[nodiscard]] bool empty() const noexcept {
        return logicalSubstepCount_ == 0U;
    }

    void clear() noexcept {
        sealedPages_.clear();
        sealedPagePrefixLogicalCounts_.clear();
        activeTailPage_.reset();
        logicalSubstepCount_ = 0U;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept;

    [[nodiscard]] std::size_t sealedPageCount() const noexcept {
        return sealedPages_.size();
    }

    [[nodiscard]] std::size_t entryCount() const noexcept;
    [[nodiscard]] std::size_t allocatedPayloadDoubleCount() const noexcept;
    [[nodiscard]] bool sharesSealedPageWith(const SurfaceFlowSeamFluxHistory& other,
                                            std::size_t pageIndex) const noexcept;
    [[nodiscard]] std::uint64_t firstCanonicalSubstep() const noexcept;
    [[nodiscard]] std::uint64_t lastCanonicalSubstep() const noexcept;

    [[nodiscard]] SurfaceFlowSeamFluxView viewAtLogicalIndex(std::size_t logicalIndex) const noexcept;
    [[nodiscard]] SurfaceFlowSeamFluxView findSubstep(std::uint64_t canonicalSubstepIndex,
                                                      std::size_t* logicalIndexOut = nullptr) const noexcept;
    [[nodiscard]] SurfaceFlowSeamFluxView lookupSubstepWithCursor(
        std::uint64_t canonicalSubstepIndex, simulation::history::HistoryConsumerCursor& cursor) const noexcept;

    [[nodiscard]] std::expected<void, std::string> appendChecked(const SurfaceFlowSeamFluxRecord& record);
    [[nodiscard]] std::expected<void, std::string> appendViewChecked(const SurfaceFlowSeamFluxView& fluxView);
    [[nodiscard]] std::expected<void, std::string> appendZeroIntervalChecked(std::uint64_t firstCanonicalSubstepIndex,
                                                                             std::uint64_t lastCanonicalSubstepIndex,
                                                                             std::uint32_t edgeSlotCount);

    // Validates session identity, skips identical shared sealed prefix pages in O(1) per page, and validates all delta
    // entries without mutating this channel.
    [[nodiscard]] std::expected<void, std::string> validateMergeFrom(const SurfaceFlowSeamFluxHistory& source) const;

    // Atomically merges delta entries from source into this channel (leaving this channel unchanged on any error).
    [[nodiscard]] std::expected<void, std::string> mergeFrom(const SurfaceFlowSeamFluxHistory& source);

    [[nodiscard]] const SeamFluxHistoryPage* pageAt(std::size_t pageIndex) const noexcept;
    [[nodiscard]] std::size_t pageStartLogicalIndex(std::size_t pageIndex) const noexcept;

    [[nodiscard]] ConstIterator begin() const noexcept {
        return ConstIterator(this, 0U);
    }

    [[nodiscard]] ConstIterator end() const noexcept {
        return ConstIterator(this, size());
    }

    [[nodiscard]] ConstIterator cbegin() const noexcept {
        return begin();
    }

    [[nodiscard]] ConstIterator cend() const noexcept {
        return end();
    }

    [[nodiscard]] bool operator==(const SurfaceFlowSeamFluxHistory& other) const;

  private:
    [[nodiscard]] static SurfaceFlowSeamFluxView buildEntryView(const SeamFluxHistoryPage& page,
                                                                const SeamFluxHistoryEntry& entry,
                                                                std::uint64_t canonicalSubstepIndex) noexcept;
    [[nodiscard]] std::size_t countSharedSealedPrefixPages(const SurfaceFlowSeamFluxHistory& other) const noexcept;
    [[nodiscard]] std::expected<void, std::string> verifySessionIdentityCompatible(
        const SurfaceFlowSeamFluxHistory& source) const;
    [[nodiscard]] std::expected<void, std::string> verifyExistingZeroInterval(std::uint64_t firstCanonicalSubstepIndex,
                                                                              std::uint64_t lastCanonicalSubstepIndex,
                                                                              std::uint32_t edgeSlotCount) const;
    void sealActiveTailPageIfFull();
    [[nodiscard]] SeamFluxHistoryPage& ensureWritableTailPage();

    std::uint64_t sourceRunIdentity_ = 0U;
    std::uint64_t sourceMatterRevision_ = 0U;
    std::size_t maximumRecordCount_ = simulation::history::defaultMaximumTechnicalRecordsPerChannel;
    std::vector<std::shared_ptr<const SeamFluxHistoryPage>> sealedPages_{};
    std::vector<std::uint64_t> sealedPagePrefixLogicalCounts_{};
    std::unique_ptr<SeamFluxHistoryPage> activeTailPage_{};
    std::uint64_t logicalSubstepCount_ = 0U;
};

using SurfaceFlowSeamFluxHistoryChannel = SurfaceFlowSeamFluxHistory;

} // namespace derivean::engine::surfaceFlowPatch
