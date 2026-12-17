#pragma once

#include <compare>
#include <cstddef>
#include <iterator>
#include <type_traits>

namespace derivean::simulation::history {

template <typename ChannelType, typename Record, bool IsConst> class PagedHistoryChannelIterator final {
  public:
    using OwnerPointer = std::conditional_t<IsConst, const ChannelType*, ChannelType*>;
    using value_type = Record;
    using difference_type = std::ptrdiff_t;
    using reference = std::conditional_t<IsConst, const Record&, Record&>;
    using pointer = std::conditional_t<IsConst, const Record*, Record*>;
    using iterator_category = std::random_access_iterator_tag;

    constexpr PagedHistoryChannelIterator() noexcept = default;

    constexpr PagedHistoryChannelIterator(OwnerPointer owner, std::size_t index) noexcept
        : owner_(owner), index_(index) {
    }

    [[nodiscard]] reference operator*() const noexcept {
        return (*owner_)[index_];
    }

    [[nodiscard]] pointer operator->() const noexcept {
        return &(*owner_)[index_];
    }

    [[nodiscard]] reference operator[](difference_type offset) const noexcept {
        return (*owner_)[static_cast<std::size_t>(static_cast<difference_type>(index_) + offset)];
    }

    PagedHistoryChannelIterator& operator++() noexcept {
        ++index_;
        return *this;
    }

    PagedHistoryChannelIterator operator++(int) noexcept {
        auto copy = *this;
        ++index_;
        return copy;
    }

    PagedHistoryChannelIterator& operator--() noexcept {
        --index_;
        return *this;
    }

    PagedHistoryChannelIterator operator--(int) noexcept {
        auto copy = *this;
        --index_;
        return copy;
    }

    PagedHistoryChannelIterator& operator+=(difference_type offset) noexcept {
        index_ = static_cast<std::size_t>(static_cast<difference_type>(index_) + offset);
        return *this;
    }

    PagedHistoryChannelIterator& operator-=(difference_type offset) noexcept {
        return (*this) += -offset;
    }

    [[nodiscard]] PagedHistoryChannelIterator operator+(difference_type offset) const noexcept {
        auto copy = *this;
        copy += offset;
        return copy;
    }

    [[nodiscard]] PagedHistoryChannelIterator operator-(difference_type offset) const noexcept {
        auto copy = *this;
        copy -= offset;
        return copy;
    }

    [[nodiscard]] difference_type operator-(const PagedHistoryChannelIterator& other) const noexcept {
        return static_cast<difference_type>(index_) - static_cast<difference_type>(other.index_);
    }

    [[nodiscard]] bool operator==(const PagedHistoryChannelIterator& other) const noexcept = default;

    [[nodiscard]] auto operator<=>(const PagedHistoryChannelIterator& other) const noexcept {
        return index_ <=> other.index_;
    }

  private:
    OwnerPointer owner_ = nullptr;
    std::size_t index_ = 0U;
};

} // namespace derivean::simulation::history
