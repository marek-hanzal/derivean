#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

enum class SandboxLightingPreset : std::uint8_t {
    Morning = 0U,
    Noon = 1U,
    GoldenHour = 2U,
    Twilight = 3U,
    Night = 4U,
    Custom = 5U,
};

[[nodiscard]] constexpr std::string_view sandboxLightingPresetIdentifier(SandboxLightingPreset preset) noexcept {
    switch (preset) {
    case SandboxLightingPreset::Morning:
        return "morning";
    case SandboxLightingPreset::Noon:
        return "noon";
    case SandboxLightingPreset::GoldenHour:
        return "golden";
    case SandboxLightingPreset::Twilight:
        return "twilight";
    case SandboxLightingPreset::Night:
        return "night";
    case SandboxLightingPreset::Custom:
        return "custom";
    }
    return "morning";
}

[[nodiscard]] constexpr std::string_view sandboxLightingPresetLabel(SandboxLightingPreset preset) noexcept {
    switch (preset) {
    case SandboxLightingPreset::Morning:
        return "Morning";
    case SandboxLightingPreset::Noon:
        return "Noon";
    case SandboxLightingPreset::GoldenHour:
        return "Golden";
    case SandboxLightingPreset::Twilight:
        return "Twilight";
    case SandboxLightingPreset::Night:
        return "Night";
    case SandboxLightingPreset::Custom:
        return "Custom";
    }
    return "Morning";
}

[[nodiscard]] constexpr std::optional<SandboxLightingPreset> parseSandboxLightingPreset(
    std::string_view identifier) noexcept {
    if (identifier == "morning") {
        return SandboxLightingPreset::Morning;
    }
    if (identifier == "noon") {
        return SandboxLightingPreset::Noon;
    }
    if (identifier == "golden" || identifier == "goldenHour") {
        return SandboxLightingPreset::GoldenHour;
    }
    if (identifier == "twilight") {
        return SandboxLightingPreset::Twilight;
    }
    if (identifier == "night") {
        return SandboxLightingPreset::Night;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
