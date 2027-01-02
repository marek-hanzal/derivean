#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerZoneDomain.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <string_view>
#include <type_traits>

namespace derivean::engine::frameProfiler {

#if DERIVEAN_ENABLE_FRAME_PROFILER

// Compile-time zone descriptor carrying a consteval 64-bit StringIdentifier (#837) and a static literal view.
struct FrameProfilerZoneDescriptor {
    stringIdentifier::StringIdentifier identifier{};
    std::string_view displayName{};
    FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu;
};

[[nodiscard]] consteval stringIdentifier::StringIdentifier normalizeZoneStringIdentifier(
    stringIdentifier::StringIdentifier rawIdentifier) noexcept {
    if (rawIdentifier.value == frameProfilerInitializingZoneSentinel) {
        return stringIdentifier::StringIdentifier{frameProfilerReservedSentinelFallback};
    }
    return rawIdentifier;
}

template <std::size_t CharacterCount>
[[nodiscard]] consteval FrameProfilerZoneDescriptor makeCompileTimeZoneDescriptor(
    const char (&literal)[CharacterCount], FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu) noexcept {
    const std::size_t length =
        (CharacterCount > 0U && literal[CharacterCount - 1U] == '\0') ? (CharacterCount - 1U) : CharacterCount;
    const std::string_view literalView{literal, length};
    return FrameProfilerZoneDescriptor{
        .identifier = normalizeZoneStringIdentifier(stringIdentifier::hashStringIdentifier(literalView)),
        .displayName = literalView,
        .domain = domain,
    };
}

[[nodiscard]] consteval FrameProfilerZoneDescriptor makeCompileTimeZoneDescriptor(
    std::string_view literalView, FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu) noexcept {
    return FrameProfilerZoneDescriptor{
        .identifier = normalizeZoneStringIdentifier(stringIdentifier::hashStringIdentifier(literalView)),
        .displayName = literalView,
        .domain = domain,
    };
}

static_assert(std::is_trivially_copyable_v<FrameProfilerZoneDescriptor>);

#else

// Empty trivial carrier when DERIVEAN_ENABLE_FRAME_PROFILER == 0 so disabled scopes emit zero data symbols.
struct FrameProfilerZoneDescriptor {};

template <std::size_t CharacterCount>
[[nodiscard]] consteval FrameProfilerZoneDescriptor makeCompileTimeZoneDescriptor(
    const char (&)[CharacterCount], FrameProfilerZoneDomain = FrameProfilerZoneDomain::Cpu) noexcept {
    return {};
}

[[nodiscard]] consteval FrameProfilerZoneDescriptor makeCompileTimeZoneDescriptor(
    std::string_view, FrameProfilerZoneDomain = FrameProfilerZoneDomain::Cpu) noexcept {
    return {};
}

static_assert(std::is_empty_v<FrameProfilerZoneDescriptor>);
static_assert(std::is_trivial_v<FrameProfilerZoneDescriptor>);

#endif

} // namespace derivean::engine::frameProfiler
