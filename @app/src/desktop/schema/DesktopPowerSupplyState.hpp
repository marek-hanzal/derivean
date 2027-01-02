#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::application {

// Operating-system power source classification mapped from SDL_GetPowerInfo.
enum class DesktopPowerSupplyState : std::uint8_t {
    Unknown = 0U,
    OnBattery = 1U,
    PluggedIn = 2U,
};

struct DesktopPowerStatus {
    DesktopPowerSupplyState supplyState = DesktopPowerSupplyState::Unknown;
    int remainingBatteryPercent = -1;
    int remainingBatterySeconds = -1;

    bool operator==(const DesktopPowerStatus&) const = default;
};

[[nodiscard]] constexpr std::string_view desktopPowerSupplyStateIdentifier(
    DesktopPowerSupplyState supplyState) noexcept {
    switch (supplyState) {
    case DesktopPowerSupplyState::Unknown:
        return "unknown";
    case DesktopPowerSupplyState::OnBattery:
        return "onBattery";
    case DesktopPowerSupplyState::PluggedIn:
        return "pluggedIn";
    }
    return "unknown";
}

} // namespace derivean::application
