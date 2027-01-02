#pragma once

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/schema/DayNightTimeScaleDescriptor.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "live-surface-time/schema/LiveSurfaceWallClockStepSchedule.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::engine::liveSurfaceTime {

[[nodiscard]] constexpr std::size_t dayNightTimeScalePresetIndex(DayNightTimeScalePreset preset) noexcept {
    const auto rawIndex = static_cast<std::size_t>(preset);
    return std::min(rawIndex, dayNightTimeScaleDescriptors.size() - 1U);
}

[[nodiscard]] constexpr DayNightTimeScalePreset clampDayNightTimeScalePreset(DayNightTimeScalePreset preset) noexcept {
    return dayNightTimeScaleDescriptors[dayNightTimeScalePresetIndex(preset)].preset;
}

[[nodiscard]] constexpr DayNightTimeScaleDescriptor describeDayNightTimeScalePreset(
    DayNightTimeScalePreset preset) noexcept {
    return dayNightTimeScaleDescriptors[dayNightTimeScalePresetIndex(preset)];
}

[[nodiscard]] constexpr std::uint32_t dayNightTimeScaleMultiplier(DayNightTimeScalePreset preset) noexcept {
    return describeDayNightTimeScalePreset(preset).multiplier;
}

[[nodiscard]] constexpr stringIdentifier::StringIdentifier dayNightTimeScaleStringIdentifier(
    DayNightTimeScalePreset preset) noexcept {
    return describeDayNightTimeScalePreset(preset).stableKeyIdentifier;
}

[[nodiscard]] constexpr std::string_view dayNightTimeScaleIdentifier(DayNightTimeScalePreset preset) noexcept {
    return describeDayNightTimeScalePreset(preset).identifier;
}

[[nodiscard]] constexpr std::string_view dayNightTimeScaleShortLabel(DayNightTimeScalePreset preset) noexcept {
    return describeDayNightTimeScalePreset(preset).shortLabel;
}

[[nodiscard]] constexpr bool isDayNightTimeScalePlaying(DayNightTimeScalePreset preset) noexcept {
    return dayNightTimeScaleMultiplier(preset) > 0U;
}

[[nodiscard]] constexpr DayNightTimeScalePreset resolveResumedDayNightTimeScalePreset(
    DayNightTimeScalePreset rememberedPreset) noexcept {
    const DayNightTimeScalePreset clampedPreset = clampDayNightTimeScalePreset(rememberedPreset);
    return isDayNightTimeScalePlaying(clampedPreset) ? clampedPreset : defaultDayNightTimeScalePreset;
}

[[nodiscard]] constexpr DayNightTimeScalePreset stepDayNightTimeScalePreset(DayNightTimeScalePreset currentPreset,
                                                                            int deltaSteps) noexcept {
    const auto currentIndex = static_cast<std::ptrdiff_t>(dayNightTimeScalePresetIndex(currentPreset));
    const auto maximumIndex = static_cast<std::ptrdiff_t>(dayNightTimeScaleDescriptors.size() - 1U);
    const auto clampedIndex =
        std::clamp(currentIndex + static_cast<std::ptrdiff_t>(deltaSteps), std::ptrdiff_t{0}, maximumIndex);
    return dayNightTimeScaleDescriptors[static_cast<std::size_t>(clampedIndex)].preset;
}

[[nodiscard]] constexpr std::optional<DayNightTimeScalePreset> findDayNightTimeScalePresetByStringIdentifier(
    stringIdentifier::StringIdentifier identifier) noexcept {
    switch (identifier.value) {
    case stringIdentifier::makeCompileTimeStringIdentifier("0x").value:
    case stringIdentifier::makeCompileTimeStringIdentifier("paused").value:
        return DayNightTimeScalePreset::Paused;
    case stringIdentifier::makeCompileTimeStringIdentifier("1x").value:
        return DayNightTimeScalePreset::RealTime;
    case stringIdentifier::makeCompileTimeStringIdentifier("30x").value:
        return DayNightTimeScalePreset::DefaultAccelerated;
    case stringIdentifier::makeCompileTimeStringIdentifier("120x").value:
        return DayNightTimeScalePreset::Fast;
    case stringIdentifier::makeCompileTimeStringIdentifier("600x").value:
        return DayNightTimeScalePreset::TimeLapse;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<DayNightTimeScalePreset> parseDayNightTimeScalePreset(
    std::string_view identifier) noexcept {
    const auto matched =
        findDayNightTimeScalePresetByStringIdentifier(stringIdentifier::hashStringIdentifier(identifier));
    if (!matched.has_value()) {
        return std::nullopt;
    }
    if (*matched == DayNightTimeScalePreset::Paused && identifier == "0x") {
        return matched;
    }
    return dayNightTimeScaleIdentifier(*matched) == identifier ? matched : std::nullopt;
}

[[nodiscard]] constexpr std::optional<DayNightTimeScalePreset> findDayNightTimeScalePresetByMultiplier(
    std::uint32_t multiplier) noexcept {
    for (const auto& descriptor : dayNightTimeScaleDescriptors) {
        if (descriptor.multiplier == multiplier) {
            return descriptor.preset;
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline LiveSurfaceWallClockStepSchedule computeLiveSurfaceWallClockStepSchedule(
    double wallClockDeltaSeconds, DayNightTimeScalePreset preset) noexcept {
    if (!std::isfinite(wallClockDeltaSeconds) || !(wallClockDeltaSeconds > 0.0)) {
        return LiveSurfaceWallClockStepSchedule{};
    }
    const std::uint32_t multiplier = dayNightTimeScaleMultiplier(preset);
    if (multiplier == 0U) {
        return LiveSurfaceWallClockStepSchedule{
            .astronomicalDeltaSeconds = 0.0,
            .localSurfacePhysicsDeltaSeconds = 0.0,
            .playerPhysicsDeltaSeconds = wallClockDeltaSeconds,
            .activeMultiplier = 0U,
            .advancesWorldTime = false,
        };
    }
    return LiveSurfaceWallClockStepSchedule{
        .astronomicalDeltaSeconds = wallClockDeltaSeconds * static_cast<double>(multiplier),
        .localSurfacePhysicsDeltaSeconds = wallClockDeltaSeconds,
        .playerPhysicsDeltaSeconds = wallClockDeltaSeconds,
        .activeMultiplier = multiplier,
        .advancesWorldTime = true,
    };
}

} // namespace derivean::engine::liveSurfaceTime
