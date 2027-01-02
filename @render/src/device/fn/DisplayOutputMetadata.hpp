#pragma once

#include "device/schema/DisplayOutputMode.hpp"

#include <SDL3/SDL_gpu.h>
#include <optional>
#include <string_view>

namespace derivean::render::device {

[[nodiscard]] constexpr std::string_view highDynamicRangePreferenceIdentifier(
    HighDynamicRangePreference preference) noexcept {
    switch (preference) {
    case HighDynamicRangePreference::Automatic:
        return "auto";
    case HighDynamicRangePreference::ForceSdr:
        return "off";
    }
    return "auto";
}

[[nodiscard]] constexpr std::optional<HighDynamicRangePreference> parseHighDynamicRangePreference(
    std::string_view identifier) noexcept {
    if (identifier == "auto") {
        return HighDynamicRangePreference::Automatic;
    }
    if (identifier == "off" || identifier == "sdr") {
        return HighDynamicRangePreference::ForceSdr;
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::string_view displayOutputModeIdentifier(DisplayOutputMode outputMode) noexcept {
    switch (outputMode) {
    case DisplayOutputMode::StandardDynamicRange:
        return "sdr";
    case DisplayOutputMode::AppleExtendedDynamicRange:
        return "edr";
    case DisplayOutputMode::Hdr10PqRec2020:
        return "hdr10";
    }
    return "sdr";
}

[[nodiscard]] constexpr std::string_view displayOutputModeShortBadge(DisplayOutputMode outputMode) noexcept {
    switch (outputMode) {
    case DisplayOutputMode::StandardDynamicRange:
        return "SDR";
    case DisplayOutputMode::AppleExtendedDynamicRange:
        return "EDR";
    case DisplayOutputMode::Hdr10PqRec2020:
        return "HDR10";
    }
    return "SDR";
}

[[nodiscard]] constexpr std::string_view swapchainCompositionIdentifier(
    SDL_GPUSwapchainComposition composition) noexcept {
    switch (composition) {
    case SDL_GPU_SWAPCHAINCOMPOSITION_SDR:
        return "sdr";
    case SDL_GPU_SWAPCHAINCOMPOSITION_SDR_LINEAR:
        return "sdrLinear";
    case SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR:
        return "hdrExtendedLinear";
    case SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084:
        return "hdr10St2084";
    }
    return "sdr";
}

[[nodiscard]] constexpr std::string_view swapchainTextureFormatIdentifier(SDL_GPUTextureFormat textureFormat) noexcept {
    switch (textureFormat) {
    case SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM:
        return "B8G8R8A8_UNORM";
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM:
        return "R8G8B8A8_UNORM";
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
        return "R16G16B16A16_FLOAT";
    case SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM:
        return "R10G10B10A2_UNORM";
    default:
        return "other";
    }
}

} // namespace derivean::render::device
