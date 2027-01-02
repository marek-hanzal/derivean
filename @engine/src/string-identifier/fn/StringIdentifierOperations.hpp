#pragma once

#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace derivean::engine::stringIdentifier {

// Steele, Lea, & Flood (2014) SplitMix64 finalizer (docs/credits.md) providing full 64-bit avalanche
// for hash-table bucket indexing and composite key mixing.
[[nodiscard]] constexpr std::uint64_t mixStringIdentifierBucketHash(std::uint64_t rawValue) noexcept {
    std::uint64_t mixed = rawValue;
    mixed = (mixed ^ (mixed >> 30U)) * splitMix64MultiplierFirst;
    mixed = (mixed ^ (mixed >> 27U)) * splitMix64MultiplierSecond;
    return mixed ^ (mixed >> 31U);
}

// RFC 9923 / Fowler, Noll, & Vo (1994) 64-bit FNV-1a digest over raw byte sequence (docs/credits.md).
// Empty input returns emptyStringIdentifierValue (0ULL); non-empty digests folding to 0ULL map to 1ULL.
[[nodiscard]] constexpr std::uint64_t computeFowlerNollVo1a64Bytes(std::string_view text) noexcept {
    if (text.empty()) {
        return emptyStringIdentifierValue;
    }
    std::uint64_t digest = fowlerNollVo1a64OffsetBasis;
    for (const char character : text) {
        digest ^= static_cast<std::uint64_t>(static_cast<unsigned char>(character));
        digest *= fowlerNollVo1a64Prime;
    }
    return digest != emptyStringIdentifierValue ? digest : nonEmptyZeroHashFallbackValue;
}

// Runtime and constexpr 64-bit symbol hashing matching makeCompileTimeStringIdentifier bit-for-bit.
[[nodiscard]] constexpr StringIdentifier hashStringIdentifier(std::string_view text) noexcept {
    return StringIdentifier{computeFowlerNollVo1a64Bytes(text)};
}

// Guaranteed compile-time 64-bit symbol hash evaluated strictly during compilation (consteval).
[[nodiscard]] consteval StringIdentifier makeCompileTimeStringIdentifier(std::string_view text) noexcept {
    return hashStringIdentifier(text);
}

// Order-dependent, domain-separated 64-bit composition of a StringIdentifier with an integer discriminator
// (e.g., graphics pipeline cache identifier + texture format, or archetype identifier + column index).
[[nodiscard]] constexpr StringIdentifier combineStringIdentifierWithInteger(StringIdentifier baseIdentifier,
                                                                            std::uint64_t integerTag) noexcept {
    const std::uint64_t combined = mixStringIdentifierBucketHash(
        baseIdentifier.value ^ mixStringIdentifierBucketHash(integerTag + splitMix64GoldenGamma));
    return StringIdentifier{combined != emptyStringIdentifierValue ? combined : nonEmptyZeroHashFallbackValue};
}

// Order-dependent, domain-separated 64-bit composition of two StringIdentifier values (non-commutative:
// combine(A, B) != combine(B, A), and boundary-safe: combine("a", "bc") != combine("ab", "c")).
[[nodiscard]] constexpr StringIdentifier combineStringIdentifiers(StringIdentifier firstIdentifier,
                                                                  StringIdentifier secondIdentifier) noexcept {
    return combineStringIdentifierWithInteger(firstIdentifier, secondIdentifier.value);
}

// Compile-time / constexpr invariant check verifying every entry in a table has a valid non-empty
// StringIdentifier matching its canonical text key and that all identifiers in the table are pairwise distinct.
template <typename TableRange, typename IdentifierProjector, typename TextKeyProjector>
[[nodiscard]] constexpr bool verifyUniqueStringIdentifierTable(const TableRange& tableEntries,
                                                               IdentifierProjector&& projectIdentifier,
                                                               TextKeyProjector&& projectTextKey) noexcept {
    const std::size_t entryCount = tableEntries.size();
    for (std::size_t firstIndex = 0U; firstIndex < entryCount; ++firstIndex) {
        const StringIdentifier firstIdentifier = projectIdentifier(tableEntries[firstIndex]);
        if (firstIdentifier.isEmpty() ||
            firstIdentifier != hashStringIdentifier(projectTextKey(tableEntries[firstIndex]))) {
            return false;
        }
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < entryCount; ++secondIndex) {
            if (firstIdentifier == projectIdentifier(tableEntries[secondIndex])) {
                return false;
            }
        }
    }
    return true;
}

namespace literals {

[[nodiscard]] consteval StringIdentifier operator""_stringIdentifier(const char* characters,
                                                                     std::size_t characterCount) noexcept {
    return makeCompileTimeStringIdentifier(std::string_view{characters, characterCount});
}

} // namespace literals

} // namespace derivean::engine::stringIdentifier
