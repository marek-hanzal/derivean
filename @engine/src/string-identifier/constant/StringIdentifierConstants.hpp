#pragma once

#include <cstdint>

// Compile-time gate for the global debug/inspector reverse-lookup registry (#768).
// Enabled automatically in debug builds (!NDEBUG) and explicit inspector builds (DERIVEAN_INSPECTOR_BUILD);
// compiled out completely in shipping release builds so hot paths carry zero registry/allocation overhead.
#if !defined(DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY)
#if !defined(NDEBUG) || defined(DERIVEAN_INSPECTOR_BUILD)
#define DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY 1
#else
#define DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY 0
#endif
#endif

namespace derivean::engine::stringIdentifier {

inline constexpr bool stringIdentifierDebugRegistryCompileTimeEnabled =
    (DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY != 0);

// RFC 9923 / Fowler, Noll, & Vo (1994) 64-bit FNV-1a parameters (docs/credits.md).
inline constexpr std::uint64_t fowlerNollVo1a64OffsetBasis = 14695981039346656037ULL;
inline constexpr std::uint64_t fowlerNollVo1a64Prime = 1099511628211ULL;

// Sentinel value reserved exclusively for empty / unset StringIdentifier instances.
inline constexpr std::uint64_t emptyStringIdentifierValue = 0ULL;

// Non-empty strings whose 64-bit FNV-1a digest happens to fold to zero map to 1ULL so emptyStringIdentifierValue
// remains strictly unambiguous as the empty sentinel.
inline constexpr std::uint64_t nonEmptyZeroHashFallbackValue = 1ULL;

// Steele, Lea, & Flood (2014) SplitMix64 mixing constants for full 64-bit avalanche in bucket hashing and
// domain-separated composite identifier derivation (docs/credits.md).
inline constexpr std::uint64_t splitMix64GoldenGamma = 0x9E3779B97F4A7C15ULL;
inline constexpr std::uint64_t splitMix64MultiplierFirst = 0xBF58476D1CE4E5B9ULL;
inline constexpr std::uint64_t splitMix64MultiplierSecond = 0x94D049BB133111EBULL;

} // namespace derivean::engine::stringIdentifier
