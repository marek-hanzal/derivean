#pragma once

#include "planet-surface/schema/SurfaceFlashlightBeam.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"

#include <optional>
#include <string_view>

namespace derivean::render::world {

[[nodiscard]] constexpr SurfaceFlashlightBeam readSurfaceFlashlightBeam(SurfaceFlashlightMode mode) noexcept {
    switch (mode) {
    case SurfaceFlashlightMode::Off:
        return {};
    case SurfaceFlashlightMode::Pocket:
        return {.power = 3.2f,
                .rangeMeters = 48.0f,
                .innerCosine = 0.95f,
                .outerCosine = 0.82f,
                .referenceDistanceMeters = 9.0f};
    case SurfaceFlashlightMode::Searchlight:
        return {.power = 9.5f,
                .rangeMeters = 160.0f,
                .innerCosine = 0.97f,
                .outerCosine = 0.88f,
                .referenceDistanceMeters = 22.0f};
    case SurfaceFlashlightMode::Flood:
        return {.power = 18.0f,
                .rangeMeters = 320.0f,
                .innerCosine = 0.88f,
                .outerCosine = 0.65f,
                .referenceDistanceMeters = 36.0f};
    }
    return {};
}

[[nodiscard]] constexpr SurfaceFlashlightMode nextSurfaceFlashlightMode(SurfaceFlashlightMode mode) noexcept {
    switch (mode) {
    case SurfaceFlashlightMode::Off:
        return SurfaceFlashlightMode::Pocket;
    case SurfaceFlashlightMode::Pocket:
        return SurfaceFlashlightMode::Searchlight;
    case SurfaceFlashlightMode::Searchlight:
        return SurfaceFlashlightMode::Flood;
    case SurfaceFlashlightMode::Flood:
        return SurfaceFlashlightMode::Off;
    }
    return SurfaceFlashlightMode::Off;
}

[[nodiscard]] constexpr std::string_view surfaceFlashlightModeLabel(SurfaceFlashlightMode mode) noexcept {
    switch (mode) {
    case SurfaceFlashlightMode::Off:
        return "Off";
    case SurfaceFlashlightMode::Pocket:
        return "Pocket";
    case SurfaceFlashlightMode::Searchlight:
        return "Searchlight";
    case SurfaceFlashlightMode::Flood:
        return "Flood";
    }
    return "Off";
}

[[nodiscard]] constexpr std::string_view surfaceFlashlightModeIdentifier(SurfaceFlashlightMode mode) noexcept {
    switch (mode) {
    case SurfaceFlashlightMode::Off:
        return "off";
    case SurfaceFlashlightMode::Pocket:
        return "pocket";
    case SurfaceFlashlightMode::Searchlight:
        return "searchlight";
    case SurfaceFlashlightMode::Flood:
        return "flood";
    }
    return "off";
}

[[nodiscard]] constexpr std::optional<SurfaceFlashlightMode> parseSurfaceFlashlightMode(
    std::string_view identifier) noexcept {
    if (identifier == "off") {
        return SurfaceFlashlightMode::Off;
    }
    if (identifier == "pocket") {
        return SurfaceFlashlightMode::Pocket;
    }
    if (identifier == "searchlight") {
        return SurfaceFlashlightMode::Searchlight;
    }
    if (identifier == "flood") {
        return SurfaceFlashlightMode::Flood;
    }
    return std::nullopt;
}

} // namespace derivean::render::world
