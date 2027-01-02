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
    Cirrus = 4U,
    MultiLayerCombo = 5U,
    TerrainBounce = 6U,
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
    case SandboxWeatherPreset::Cirrus:
        return "cirrus";
    case SandboxWeatherPreset::MultiLayerCombo:
        return "multi-layer-combo";
    case SandboxWeatherPreset::TerrainBounce:
        return "terrain-bounce";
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
    case SandboxWeatherPreset::Cirrus:
        return "Cirrus";
    case SandboxWeatherPreset::MultiLayerCombo:
        return "Multi-Layer";
    case SandboxWeatherPreset::TerrainBounce:
        return "Terrain Bounce";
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
    if (identifier == "d6-overcast" || identifier == "overcastD6" || identifier == "overcast" ||
        identifier == "stratus-overcast") {
        return SandboxWeatherPreset::OvercastD6;
    }
    if (identifier == "cirrus") {
        return SandboxWeatherPreset::Cirrus;
    }
    if (identifier == "multi-layer-combo" || identifier == "multiLayerCombo") {
        return SandboxWeatherPreset::MultiLayerCombo;
    }
    if (identifier == "terrain-bounce" || identifier == "terrainBounce") {
        return SandboxWeatherPreset::TerrainBounce;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
