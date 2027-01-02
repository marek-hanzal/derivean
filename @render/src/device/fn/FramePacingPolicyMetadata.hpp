#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "device/schema/FramePacingPolicy.hpp"

#include <SDL3/SDL_gpu.h>
#include <optional>
#include <string_view>

namespace derivean::render::device {

[[nodiscard]] constexpr std::string_view framePacingPolicyIdentifier(FramePacingPolicy policy) noexcept {
    switch (policy) {
    case FramePacingPolicy::AdaptiveDisplayRefresh:
        return "adaptive";
    case FramePacingPolicy::LowLatencyCap60:
        return "cap60";
    case FramePacingPolicy::LowLatencyCap120:
        return "cap120";
    case FramePacingPolicy::QuietLaptop:
        return "quietLaptop";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::string_view framePacingPolicyDisplayLabel(FramePacingPolicy policy) noexcept {
    switch (policy) {
    case FramePacingPolicy::AdaptiveDisplayRefresh:
        return "VRR Auto";
    case FramePacingPolicy::LowLatencyCap60:
        return "60 Hz";
    case FramePacingPolicy::LowLatencyCap120:
        return "120 Hz";
    case FramePacingPolicy::QuietLaptop:
        return "Quiet";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::optional<FramePacingPolicy> parseFramePacingPolicy(std::string_view identifier) noexcept {
    if (identifier == "adaptive") {
        return FramePacingPolicy::AdaptiveDisplayRefresh;
    }
    if (identifier == "cap60") {
        return FramePacingPolicy::LowLatencyCap60;
    }
    if (identifier == "cap120") {
        return FramePacingPolicy::LowLatencyCap120;
    }
    if (identifier == "quietLaptop") {
        return FramePacingPolicy::QuietLaptop;
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::string_view quietLaptopModeSettingIdentifier(QuietLaptopModeSetting setting) noexcept {
    switch (setting) {
    case QuietLaptopModeSetting::Automatic:
        return "auto";
    case QuietLaptopModeSetting::Enabled:
        return "on";
    case QuietLaptopModeSetting::Disabled:
        return "off";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::string_view quietLaptopModeSettingDisplayLabel(QuietLaptopModeSetting setting) noexcept {
    switch (setting) {
    case QuietLaptopModeSetting::Automatic:
        return "Auto";
    case QuietLaptopModeSetting::Enabled:
        return "On";
    case QuietLaptopModeSetting::Disabled:
        return "Off";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::optional<QuietLaptopModeSetting> parseQuietLaptopModeSetting(
    std::string_view identifier) noexcept {
    if (identifier == "auto") {
        return QuietLaptopModeSetting::Automatic;
    }
    if (identifier == "on") {
        return QuietLaptopModeSetting::Enabled;
    }
    if (identifier == "off") {
        return QuietLaptopModeSetting::Disabled;
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::string_view quietThrottleStateIdentifier(QuietThrottleState state) noexcept {
    switch (state) {
    case QuietThrottleState::Active:
        return "active";
    case QuietThrottleState::InstantInputWake:
        return "inputWake";
    case QuietThrottleState::BatteryCapped:
        return "batteryCap";
    case QuietThrottleState::ModalQuiet:
        return "modalQuiet";
    case QuietThrottleState::UnfocusedQuiet:
        return "unfocusedQuiet";
    case QuietThrottleState::MinimizedSuspended:
        return "minimized";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::string_view swapchainPresentModeIdentifier(SDL_GPUPresentMode presentMode) noexcept {
    switch (presentMode) {
    case SDL_GPU_PRESENTMODE_VSYNC:
        return "vsync";
    case SDL_GPU_PRESENTMODE_MAILBOX:
        return "mailbox";
    case SDL_GPU_PRESENTMODE_IMMEDIATE:
        return "immediate";
    }
    return "vsync";
}

[[nodiscard]] constexpr std::string_view swapchainPresentModeBadge(SDL_GPUPresentMode presentMode) noexcept {
    switch (presentMode) {
    case SDL_GPU_PRESENTMODE_VSYNC:
        return "VSYNC";
    case SDL_GPU_PRESENTMODE_MAILBOX:
        return "MAILBOX";
    case SDL_GPU_PRESENTMODE_IMMEDIATE:
        return "IMMEDIATE";
    }
    return "VSYNC";
}

} // namespace derivean::render::device
