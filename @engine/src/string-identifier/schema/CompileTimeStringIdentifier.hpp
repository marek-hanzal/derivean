#pragma once

#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <cstdint>
#include <string_view>
#include <type_traits>

namespace derivean::engine::stringIdentifier {

// Compile-time symbol key carrier whose string-literal and string_view constructors are strictly consteval.
// In shipping release builds (DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY == 0), this carries only the
// 64-bit StringIdentifier (8 bytes, zero string pointers). In dev/inspector builds, it also preserves the
// compile-time debug string view for optional reverse-lookup registration (#768).
struct CompileTimeStringIdentifier {
    StringIdentifier identifier{};
#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY
    std::string_view debugText{};
#endif

    constexpr CompileTimeStringIdentifier() noexcept = default;
    constexpr CompileTimeStringIdentifier(const CompileTimeStringIdentifier&) noexcept = default;
    constexpr CompileTimeStringIdentifier& operator=(const CompileTimeStringIdentifier&) noexcept = default;

    template <std::size_t CharacterCount>
    consteval CompileTimeStringIdentifier(const char (&literal)[CharacterCount]) noexcept
        : identifier(hashStringIdentifier(std::string_view{
              literal,
              (CharacterCount > 0U && literal[CharacterCount - 1U] == '\0') ? (CharacterCount - 1U) : CharacterCount}))
#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY
          ,
          debugText(literal, (CharacterCount > 0U && literal[CharacterCount - 1U] == '\0') ? (CharacterCount - 1U)
                                                                                           : CharacterCount)
#endif
    {
    }

    consteval CompileTimeStringIdentifier(std::string_view text) noexcept
        : identifier(hashStringIdentifier(text))
#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY
          ,
          debugText(text)
#endif
    {
    }

    [[nodiscard]] constexpr StringIdentifier toStringIdentifier() const noexcept {
        return identifier;
    }

    [[nodiscard]] constexpr std::uint64_t hashValue() const noexcept {
        return identifier.value;
    }

    [[nodiscard]] constexpr bool isEmpty() const noexcept {
        return identifier.isEmpty();
    }

    [[nodiscard]] constexpr bool isValid() const noexcept {
        return identifier.isValid();
    }

    [[nodiscard]] constexpr std::string_view debugTextView() const noexcept {
#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY
        return debugText;
#else
        return {};
#endif
    }

    [[nodiscard]] constexpr bool operator==(const CompileTimeStringIdentifier& other) const noexcept {
        return identifier == other.identifier;
    }

    [[nodiscard]] constexpr bool operator==(StringIdentifier other) const noexcept {
        return identifier == other;
    }
};

static_assert(std::is_trivially_copyable_v<CompileTimeStringIdentifier>);
#if !DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY
static_assert(sizeof(CompileTimeStringIdentifier) == sizeof(StringIdentifier));
#endif

} // namespace derivean::engine::stringIdentifier
