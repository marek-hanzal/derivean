#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Compact per-cell vertical geological stratigraphy profile for splitting cliff wall risers along exact
// physical layer contacts ([0]=Surface Cap, [1]=Upper Crust, [2]=Lower Crust, [3]=Basement).
struct StratigraphicWallProfile {
    std::array<std::int32_t, 3U> contactLayers{};
    std::array<float, 4U> packedBandAlbedos{};
    bool active = false;
};

[[nodiscard]] inline StratigraphicWallProfile makeStratigraphicWallProfile(
    const engine::surfaceExplorer::StratigraphicColumnSample& sample) noexcept {
    if (!sample.valid) {
        return {};
    }
    StratigraphicWallProfile profile{};
    profile.active = true;
    for (std::size_t contactSlot = 0U; contactSlot < 3U; ++contactSlot) {
        profile.contactLayers[contactSlot] =
            engine::surfaceExplorer::makeSurfaceVoxelColumn(sample.contactElevationsMeters[contactSlot]).topLayer;
    }
    for (std::size_t bandSlot = 0U; bandSlot < 4U; ++bandSlot) {
        profile.packedBandAlbedos[bandSlot] = packSurfaceMatteAlbedoToSafeFloat(sample.bandMatteAlbedosRgb[bandSlot]);
    }
    return profile;
}

struct SampledSurfaceCell {
    engine::surfaceExplorer::SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float packedMatteAlbedo = 0.0f;
    StratigraphicWallProfile stratigraphy{};
};

using SampledChunkCells = std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide *
                                                             engine::surfaceExplorer::cellsPerSurfaceChunkSide>;

} // namespace derivean::render::world
