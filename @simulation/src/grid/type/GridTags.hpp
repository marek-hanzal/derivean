#pragma once

#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <vector>

namespace derivean::grid {

// Semantic spatial grid tags preventing cross-grid indexing or span substitution at compile time.
struct SynopticTag {};
struct TectonicTag {};
struct CatchmentTag {};
struct ReferenceTag {};

template <typename T>
concept SpatialGridTag = std::same_as<T, SynopticTag>
    || std::same_as<T, TectonicTag>
    || std::same_as<T, CatchmentTag>
    || std::same_as<T, ReferenceTag>;

// Zero-cost typed cell identifier bound to one semantic grid layer.
template <SpatialGridTag Tag>
struct CellId {
    int32_t value{-1};

    constexpr CellId() noexcept = default;
    constexpr explicit CellId(int32_t index) noexcept : value(index) {}

    [[nodiscard]] constexpr bool valid() const noexcept { return value >= 0; }
    [[nodiscard]] constexpr std::size_t index() const noexcept { return std::size_t(value); }

    constexpr bool operator==(const CellId&) const noexcept = default;
    constexpr auto operator<=>(const CellId&) const noexcept = default;
};

// Zero-cost non-owning span tagged with its semantic grid layer.
template <SpatialGridTag Tag, typename T>
class GridSpan {
public:
    using tag_type = Tag;
    using element_type = T;
    using value_type = std::remove_cv_t<T>;

    constexpr GridSpan() noexcept = default;
    constexpr explicit GridSpan(std::span<T> raw) noexcept : data_(raw) {}
    constexpr GridSpan(T* ptr, std::size_t count) noexcept : data_(ptr, count) {}

    template <typename U>
        requires (std::is_const_v<T> && std::same_as<std::remove_const_t<T>, U> && !std::is_const_v<U>)
    constexpr GridSpan(GridSpan<Tag, U> other) noexcept : data_(other.raw()) {}

    [[nodiscard]] constexpr T& operator[](CellId<Tag> id) const noexcept { return data_[id.index()]; }
    [[nodiscard]] constexpr std::size_t size() const noexcept { return data_.size(); }
    [[nodiscard]] constexpr bool empty() const noexcept { return data_.empty(); }
    [[nodiscard]] constexpr T* data() const noexcept { return data_.data(); }
    [[nodiscard]] constexpr std::span<T> raw() const noexcept { return data_; }
    [[nodiscard]] constexpr auto begin() const noexcept { return data_.begin(); }
    [[nodiscard]] constexpr auto end() const noexcept { return data_.end(); }

private:
    std::span<T> data_{};
};

// Zero-cost owning field vector bound to one semantic grid layer.
template <SpatialGridTag Tag, typename T>
class GridField {
public:
    using tag_type = Tag;
    using value_type = T;

    GridField() = default;
    explicit GridField(std::size_t count, const T& value = T{}) : data_(count, value) {}
    explicit GridField(std::vector<T> raw) noexcept : data_(std::move(raw)) {}

    [[nodiscard]] T& operator[](CellId<Tag> id) noexcept { return data_[id.index()]; }
    [[nodiscard]] const T& operator[](CellId<Tag> id) const noexcept { return data_[id.index()]; }

    [[nodiscard]] GridSpan<Tag, T> span() noexcept { return GridSpan<Tag, T>{std::span<T>{data_}}; }
    [[nodiscard]] GridSpan<Tag, const T> span() const noexcept { return GridSpan<Tag, const T>{std::span<const T>{data_}}; }
    [[nodiscard]] GridSpan<Tag, const T> cspan() const noexcept { return span(); }

    [[nodiscard]] std::size_t size() const noexcept { return data_.size(); }
    [[nodiscard]] bool empty() const noexcept { return data_.empty(); }
    [[nodiscard]] T* data() noexcept { return data_.data(); }
    [[nodiscard]] const T* data() const noexcept { return data_.data(); }
    [[nodiscard]] std::vector<T>& raw() noexcept { return data_; }
    [[nodiscard]] const std::vector<T>& raw() const noexcept { return data_; }

    void resize(std::size_t count) { data_.resize(count); }
    void resize(std::size_t count, const T& value) { data_.resize(count, value); }
    void assign(std::size_t count, const T& value) { data_.assign(count, value); }
    void clear() noexcept { data_.clear(); }

private:
    std::vector<T> data_{};
};

} // namespace derivean::grid
