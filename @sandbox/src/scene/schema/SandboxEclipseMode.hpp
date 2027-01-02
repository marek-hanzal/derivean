#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

// Astronomical syzygy configuration evaluated through the authoritative solar/lunar eclipse physics pipeline.
enum class SandboxEclipseMode : std::uint8_t {
    None = 0U,
    SolarTotality = 1U,
    SolarDiamondRing = 2U,
    LunarBloodMoon = 3U,
};

[[nodiscard]] constexpr std::string_view sandboxEclipseModeIdentifier(SandboxEclipseMode mode) noexcept {
    switch (mode) {
    case SandboxEclipseMode::None:
        return "none";
    case SandboxEclipseMode::SolarTotality:
        return "solar-totality";
    case SandboxEclipseMode::SolarDiamondRing:
        return "solar-diamond-ring";
    case SandboxEclipseMode::LunarBloodMoon:
        return "lunar-blood-moon";
    }
    return "none";
}

[[nodiscard]] constexpr std::string_view sandboxEclipseModeLabel(SandboxEclipseMode mode) noexcept {
    switch (mode) {
    case SandboxEclipseMode::None:
        return "None";
    case SandboxEclipseMode::SolarTotality:
        return "Solar Totality";
    case SandboxEclipseMode::SolarDiamondRing:
        return "Diamond Ring";
    case SandboxEclipseMode::LunarBloodMoon:
        return "Blood Moon";
    }
    return "None";
}

[[nodiscard]] constexpr std::optional<SandboxEclipseMode> parseSandboxEclipseMode(
    std::string_view identifier) noexcept {
    if (identifier == "none") {
        return SandboxEclipseMode::None;
    }
    if (identifier == "solar-totality") {
        return SandboxEclipseMode::SolarTotality;
    }
    if (identifier == "solar-diamond-ring") {
        return SandboxEclipseMode::SolarDiamondRing;
    }
    if (identifier == "lunar-blood-moon") {
        return SandboxEclipseMode::LunarBloodMoon;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
