#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

enum class SandboxWeatherPreset : std::uint8_t {
    Clear = 0U,
    CumulusHigh = 1U,
    AlpineLow = 2U,
    OvercastD6 = 3U,
};

[[nodiscard]] constexpr std::string_view sandboxWeatherPresetIdentifier(SandboxWeatherPreset preset) noexcept {
    switch (preset) {
    case SandboxWeatherPreset::Clear:
        return "clear";
    case SandboxWeatherPreset::CumulusHigh:
        return "cumulus-high";
    case SandboxWeatherPreset::AlpineLow:
        return "alpine-low";
    case SandboxWeatherPreset::OvercastD6:
        return "d6-overcast";
    }
    return "cumulus-high";
}

[[nodiscard]] constexpr std::string_view sandboxWeatherPresetLabel(SandboxWeatherPreset preset) noexcept {
    switch (preset) {
    case SandboxWeatherPreset::Clear:
        return "Clear";
    case SandboxWeatherPreset::CumulusHigh:
        return "Cumulus High";
    case SandboxWeatherPreset::AlpineLow:
        return "Alpine Low";
    case SandboxWeatherPreset::OvercastD6:
        return "D6 Overcast";
    }
    return "Cumulus High";
}

[[nodiscard]] constexpr std::optional<SandboxWeatherPreset> parseSandboxWeatherPreset(
    std::string_view identifier) noexcept {
    if (identifier == "clear") {
        return SandboxWeatherPreset::Clear;
    }
    if (identifier == "cumulus-high" || identifier == "cumulusHigh") {
        return SandboxWeatherPreset::CumulusHigh;
    }
    if (identifier == "alpine-low" || identifier == "alpineLow") {
        return SandboxWeatherPreset::AlpineLow;
    }
    if (identifier == "d6-overcast" || identifier == "overcastD6" || identifier == "overcast") {
        return SandboxWeatherPreset::OvercastD6;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
