#pragma once

#include "planet-surface/schema/SurfaceFlashlightBeam.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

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

[[nodiscard]] constexpr engine::stringIdentifier::StringIdentifier surfaceFlashlightModeStringIdentifier(
    SurfaceFlashlightMode mode) noexcept {
    switch (mode) {
    case SurfaceFlashlightMode::Off:
        return engine::stringIdentifier::makeCompileTimeStringIdentifier("off");
    case SurfaceFlashlightMode::Pocket:
        return engine::stringIdentifier::makeCompileTimeStringIdentifier("pocket");
    case SurfaceFlashlightMode::Searchlight:
        return engine::stringIdentifier::makeCompileTimeStringIdentifier("searchlight");
    case SurfaceFlashlightMode::Flood:
        return engine::stringIdentifier::makeCompileTimeStringIdentifier("flood");
    }
    return engine::stringIdentifier::makeCompileTimeStringIdentifier("off");
}

[[nodiscard]] constexpr std::optional<SurfaceFlashlightMode> parseSurfaceFlashlightModeByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    switch (identifier.value) {
    case engine::stringIdentifier::makeCompileTimeStringIdentifier("off").value:
        return SurfaceFlashlightMode::Off;
    case engine::stringIdentifier::makeCompileTimeStringIdentifier("pocket").value:
        return SurfaceFlashlightMode::Pocket;
    case engine::stringIdentifier::makeCompileTimeStringIdentifier("searchlight").value:
        return SurfaceFlashlightMode::Searchlight;
    case engine::stringIdentifier::makeCompileTimeStringIdentifier("flood").value:
        return SurfaceFlashlightMode::Flood;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<SurfaceFlashlightMode> parseSurfaceFlashlightMode(
    std::string_view identifier) noexcept {
    const auto matched =
        parseSurfaceFlashlightModeByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(identifier));
    if (matched.has_value() && surfaceFlashlightModeIdentifier(*matched) == identifier) {
        return matched;
    }
    return std::nullopt;
}

} // namespace derivean::render::world
