#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Rendered mesh pipeline band that draws the inspected point at its camera distance.
enum class SurfaceMeshLevelOfDetailBand : std::uint8_t {
    BandAThreeDimensionalSdf = 0U,
    BandBClipmap = 1U,
    BandCFar = 2U,
};

[[nodiscard]] constexpr std::string_view surfaceMeshLevelOfDetailBandLabel(SurfaceMeshLevelOfDetailBand band) noexcept {
    switch (band) {
    case SurfaceMeshLevelOfDetailBand::BandAThreeDimensionalSdf:
        return "Adaptive GPU (Near)";
    case SurfaceMeshLevelOfDetailBand::BandBClipmap:
        return "Adaptive GPU Terrain";
    case SurfaceMeshLevelOfDetailBand::BandCFar:
        break;
    }
    return "Adaptive GPU (Far)";
}

} // namespace derivean::engine::surfaceInspection
