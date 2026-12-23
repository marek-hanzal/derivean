#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline float computeOceanDecompositionLiquidWaterFraction(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition,
    float breakingWaveFoamFraction = 0.0f) noexcept {
    return computeLiquidWaterSurfaceFraction(decomposition.hasWater, decomposition.effectiveWaterDepthMeters,
                                             decomposition.seaIceBlendWeight, breakingWaveFoamFraction);
}

[[nodiscard]] inline bool computeOceanDecompositionContinuousWaterMeshFlag(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition) noexcept {
    return isContinuousLiquidWaterMesh(decomposition.hasWater, decomposition.effectiveWaterDepthMeters,
                                       decomposition.seaIceBlendWeight);
}

[[nodiscard]] inline float computeSurfaceMaterialLiquidWaterFraction(
    const engine::surfaceExplorer::SurfaceMaterialSample& sample) noexcept {
    return computeOceanDecompositionLiquidWaterFraction(sample.oceanSurfaceDecomposition,
                                                        sample.breakingWaveFoamFraction);
}

[[nodiscard]] inline bool computeSurfaceMaterialContinuousWaterMeshFlag(
    const engine::surfaceExplorer::SurfaceMaterialSample& sample) noexcept {
    return computeOceanDecompositionContinuousWaterMeshFlag(sample.oceanSurfaceDecomposition);
}

[[nodiscard]] inline float computeUniformPlanetaryLiquidWaterFraction(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    if (planetary == nullptr || !planetary->hasAuthoritativeSurfaceWater ||
        planetary->hydrosphere.cellWaterDepthMeters.empty()) {
        return 0.0f;
    }
    const double waterDepthMeters = static_cast<double>(planetary->hydrosphere.cellWaterDepthMeters.front());
    const float seaIceFraction =
        (planetary->hasAuthoritativeSeaIce && !planetary->hydrosphere.cellSurfaceIceFraction.empty())
            ? planetary->hydrosphere.cellSurfaceIceFraction.front()
            : 0.0f;
    return computeLiquidWaterSurfaceFraction(waterDepthMeters > 0.0, waterDepthMeters, seaIceFraction, 0.0f);
}

[[nodiscard]] inline bool computeUniformPlanetaryContinuousWaterMeshFlag(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    if (planetary == nullptr || !planetary->hasAuthoritativeSurfaceWater ||
        planetary->hydrosphere.cellWaterDepthMeters.empty()) {
        return false;
    }
    const double waterDepthMeters = static_cast<double>(planetary->hydrosphere.cellWaterDepthMeters.front());
    const float seaIceFraction =
        (planetary->hasAuthoritativeSeaIce && !planetary->hydrosphere.cellSurfaceIceFraction.empty())
            ? planetary->hydrosphere.cellSurfaceIceFraction.front()
            : 0.0f;
    return isContinuousLiquidWaterMesh(waterDepthMeters > 0.0, waterDepthMeters, seaIceFraction);
}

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
    float packedGapFloorAlbedo = 0.0f;
};

using SampledChunkCells = std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide *
                                                             engine::surfaceExplorer::cellsPerSurfaceChunkSide>;

} // namespace derivean::render::world
