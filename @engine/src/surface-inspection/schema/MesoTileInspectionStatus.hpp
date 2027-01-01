#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Live GPU Meso tile state at an inspected chart point.
enum class MesoTileInspectionStatus : std::uint8_t {
    OutsideActivePool = 0U,
    SeedOnly = 1U,
    LiveBaked = 2U,
};

[[nodiscard]] constexpr std::string_view mesoTileInspectionStatusKey(MesoTileInspectionStatus status) noexcept {
    switch (status) {
    case MesoTileInspectionStatus::SeedOnly:
        return "seedOnly";
    case MesoTileInspectionStatus::LiveBaked:
        return "liveBaked";
    case MesoTileInspectionStatus::OutsideActivePool:
        break;
    }
    return "outsideActivePool";
}

} // namespace derivean::engine::surfaceInspection
