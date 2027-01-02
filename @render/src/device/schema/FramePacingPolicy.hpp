#pragma once

#include <cstdint>

namespace derivean::render::device {

// User-selectable swapchain and frame-pacing policy for VRR / ProMotion / FreeSync / G-Sync and quiet operation.
enum class FramePacingPolicy : std::uint8_t {
    AdaptiveDisplayRefresh = 0U,
    LowLatencyCap60 = 1U,
    LowLatencyCap120 = 2U,
    QuietLaptop = 3U,
};

// User-selectable Quiet Laptop Mode policy controlling automatic battery, menu, and unfocused throttling.
enum class QuietLaptopModeSetting : std::uint8_t {
    Automatic = 0U,
    Enabled = 1U,
    Disabled = 2U,
};

// Active runtime throttling state produced by the Quiet Laptop Mode state machine.
enum class QuietThrottleState : std::uint8_t {
    Active = 0U,
    InstantInputWake = 1U,
    BatteryCapped = 2U,
    ModalQuiet = 3U,
    UnfocusedQuiet = 4U,
    MinimizedSuspended = 5U,
};

} // namespace derivean::render::device
