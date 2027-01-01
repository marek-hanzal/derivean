#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Which surface representation the inspection ray intersected.
enum class SurfaceInspectionHitSource : std::uint8_t {
    None = 0U,
    BandASparseSdf = 1U,
    LiveMesoTilePool = 2U,
    SurfaceReliefField = 3U,
    FarFieldSupport = 4U,
    WaterSurface = 5U,
};

[[nodiscard]] constexpr std::string_view surfaceInspectionHitSourceKey(SurfaceInspectionHitSource source) noexcept {
    switch (source) {
    case SurfaceInspectionHitSource::BandASparseSdf:
        return "bandASparseSdf";
    case SurfaceInspectionHitSource::LiveMesoTilePool:
        return "liveMesoTilePool";
    case SurfaceInspectionHitSource::SurfaceReliefField:
        return "surfaceReliefField";
    case SurfaceInspectionHitSource::FarFieldSupport:
        return "farFieldSupport";
    case SurfaceInspectionHitSource::WaterSurface:
        return "waterSurface";
    case SurfaceInspectionHitSource::None:
        break;
    }
    return "none";
}

} // namespace derivean::engine::surfaceInspection
