#pragma once

#include "history/constant/HistoryConstants.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::history {

struct PagedArenaMark {
    std::size_t pageIndex = 0U;
    std::size_t byteOffset = 0U;
    std::size_t liveBytes = 0U;
    bool hasActivePage = false;

    bool operator==(const PagedArenaMark&) const = default;
};

// Append-only 64-byte-aligned paged slab arena for pointer-stable simulation history payloads.
// Previously allocated pages never move on growth; rollbackToMark restores committed state in O(1)
// within the active page and poisons rolled-back spans under AddressSanitizer.
class PagedArena final {
  public:
    PagedArena() noexcept = default;
    explicit PagedArena(std::size_t pageBytes, std::size_t maximumArenaBytes = defaultMaximumArenaBytes) noexcept;
    ~PagedArena() noexcept;

    PagedArena(const PagedArena&) = delete;
    PagedArena& operator=(const PagedArena&) = delete;
    PagedArena(PagedArena&& other) noexcept;
    PagedArena& operator=(PagedArena&& other) noexcept;

    [[nodiscard]] void* allocateBytes(std::size_t byteCount,
                                      std::size_t alignmentBytes = historyCacheLineAlignmentBytes) noexcept;

    template <typename Element>
    [[nodiscard]] Element* allocateArray(std::size_t elementCount,
                                         std::size_t alignmentBytes = historyCacheLineAlignmentBytes) noexcept {
        if (elementCount == 0U || elementCount > (std::numeric_limits<std::size_t>::max() / sizeof(Element))) {
            return nullptr;
        }
        const std::size_t effectiveAlignment = std::max(alignmentBytes, alignof(Element));
        return static_cast<Element*>(allocateBytes(elementCount * sizeof(Element), effectiveAlignment));
    }

    [[nodiscard]] PagedArenaMark mark() const noexcept;
    void rollbackToMark(PagedArenaMark savedMark) noexcept;
    void reset() noexcept;

    [[nodiscard]] std::size_t liveBytes() const noexcept {
        return liveBytes_;
    }

    [[nodiscard]] std::size_t committedBytes() const noexcept {
        return committedBytes_;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return pages_.size();
    }

    [[nodiscard]] std::size_t pageBytes() const noexcept {
        return pageBytes_;
    }

    [[nodiscard]] std::size_t maximumArenaBytes() const noexcept {
        return maximumArenaBytes_;
    }

    [[nodiscard]] const void* pageBasePointer(std::size_t pageIndex) const noexcept;

  private:
    struct Page {
        std::byte* storage = nullptr;
        std::size_t capacityBytes = 0U;
        std::size_t usedBytes = 0U;
    };

    void releaseAllPages() noexcept;
    void releasePagesAfter(std::size_t lastRetainedPageIndex) noexcept;
    [[nodiscard]] bool acquireNextPage(std::size_t minimumCapacityBytes) noexcept;

    std::size_t pageBytes_ = defaultPagedArenaPageBytes;
    std::size_t maximumArenaBytes_ = defaultMaximumArenaBytes;
    std::vector<Page> pages_{};
    std::size_t activePageIndex_ = 0U;
    bool hasActivePage_ = false;
    std::size_t liveBytes_ = 0U;
    std::size_t committedBytes_ = 0U;
};

} // namespace derivean::simulation::history
