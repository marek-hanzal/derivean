#pragma once

#include "string-identifier/constant/StringIdentifierConstants.hpp"

#include <compare>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::stringIdentifier {

// Fixed-width 64-bit symbol identifier replacing std::string keys on engine and renderer hot paths.
// Zero heap allocations, trivially copyable, and single-instruction 64-bit equality comparison.
struct StringIdentifier {
    std::uint64_t value = emptyStringIdentifierValue;

    [[nodiscard]] constexpr bool isEmpty() const noexcept {
        return value == emptyStringIdentifierValue;
    }

    [[nodiscard]] constexpr bool isValid() const noexcept {
        return value != emptyStringIdentifierValue;
    }

    [[nodiscard]] explicit constexpr operator bool() const noexcept {
        return isValid();
    }

    [[nodiscard]] constexpr auto operator<=>(const StringIdentifier&) const noexcept = default;
    [[nodiscard]] constexpr bool operator==(const StringIdentifier&) const noexcept = default;
};

static_assert(sizeof(StringIdentifier) == sizeof(std::uint64_t));
static_assert(std::is_trivially_copyable_v<StringIdentifier>);
static_assert(std::is_standard_layout_v<StringIdentifier>);

} // namespace derivean::engine::stringIdentifier
