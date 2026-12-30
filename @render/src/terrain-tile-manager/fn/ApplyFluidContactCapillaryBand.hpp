#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render::terrainTileManager::detail {

// Maximum height above local liquid water tracked in the 4-bit linear vertex waterContactProximity channel [0..15]
// (exact 0.40 m quantization steps across 0..6.0 m; 0 encodes dry / no nearby liquid water).
inline constexpr float capillaryWaterContactMaximumRangeMeters = 6.0f;
inline constexpr float capillaryWaterContactMinimumTemperatureKelvin = 272.5f;
inline constexpr std::int32_t capillaryDilationMaximumTileEdgeMeters = 128;

[[nodiscard]] inline float computeWaterContactProximityChannel(float vertexElevationMeters,
                                                               float waterSurfaceElevationMeters,
                                                               float surfaceTemperatureKelvin,
                                                               float snowIceCoverFraction,
                                                               bool authoritativeMoltenPlate) noexcept {
    if (authoritativeMoltenPlate || !(surfaceTemperatureKelvin >= capillaryWaterContactMinimumTemperatureKelvin) ||
        snowIceCoverFraction > 0.65f || !std::isfinite(vertexElevationMeters) ||
        !std::isfinite(waterSurfaceElevationMeters)) {
        return 0.0f;
    }
    const float heightAboveWaterMeters = std::max(vertexElevationMeters - waterSurfaceElevationMeters, 0.0f);
    if (heightAboveWaterMeters >= capillaryWaterContactMaximumRangeMeters) {
        return 0.0f;
    }
    return std::clamp(1.0f - heightAboveWaterMeters / capillaryWaterContactMaximumRangeMeters, 0.0f, 1.0f);
}

[[nodiscard]] inline float mergeWaterContactProximityIntoMaterialWord(float packedMaterialWord,
                                                                      float waterContactProximity) noexcept {
    const std::uint32_t clampedCode =
        static_cast<std::uint32_t>(std::lround(std::clamp(waterContactProximity, 0.0f, 1.0f) * 15.0f)) &
        world::volumetricFourBitChannelMask;
    if (clampedCode == 0U) {
        return packedMaterialWord;
    }
    const std::uint32_t existingBits = std::bit_cast<std::uint32_t>(packedMaterialWord);
    const std::uint32_t existingCode =
        (existingBits >> world::volumetricWaterContactProximityBitShift) & world::volumetricFourBitChannelMask;
    const std::uint32_t mergedCode = std::max(existingCode, clampedCode);
    const std::uint32_t clearMask =
        ~(world::volumetricFourBitChannelMask << world::volumetricWaterContactProximityBitShift);
    const std::uint32_t updatedBits =
        (existingBits & clearMask) | (mergedCode << world::volumetricWaterContactProximityBitShift);
    return std::bit_cast<float>(updatedBits);
}

struct DilatedTileWaterSurfaceGrid {
    std::array<float, archetypeFluid::archetypeFluidSurfaceVertexCountPerTile> elevationMeters{};
    std::array<std::uint8_t, archetypeFluid::archetypeFluidSurfaceVertexCountPerTile> hasWater{};
    bool anyLiquidWater = false;
};

// Extracts active liquid-water elevations from the tile's 33x33 fluid surface mesh and dilates them by 2 cells across
// adjacent dry shoreline/gorge bank cells on near-field tiles (edgeMeters <= 128 m) so steep vertical walls immediately
// above water know exact local water level without smearing water kilometers inland on coarse LOD tiles.
[[nodiscard]] inline DilatedTileWaterSurfaceGrid buildDilatedTileWaterSurfaceGrid(
    const archetypeFluid::CompiledArchetypeFluidTile& fluidTile, std::int32_t tileEdgeMeters) noexcept {
    DilatedTileWaterSurfaceGrid grid{};
    if (!fluidTile.hasFluid || fluidTile.passKind != archetypeFluid::ArchetypeFluidPassKind::Translucent ||
        fluidTile.vertices.size() < archetypeFluid::archetypeFluidSurfaceVertexCountPerTile) {
        return grid;
    }

    constexpr std::size_t surfaceNodeCount = archetypeFluid::archetypeFluidSurfaceVertexCountPerTile;
    std::size_t liquidWaterNodeCount = 0U;
    for (std::size_t nodeIndex = 0U; nodeIndex < surfaceNodeCount; ++nodeIndex) {
        const archetypeFluid::ArchetypeFluidGpuVertex& vertex = fluidTile.vertices[nodeIndex];
        const float fluidDepthMeters = vertex.chartPositionAndDepthMeters.w;
        const float fluidMeltFraction = vertex.meltIcePresenceAndVelocity.x;
        const float surfaceIceCoverFraction = vertex.meltIcePresenceAndVelocity.y;
        const float fluidPresenceWeight = vertex.meltIcePresenceAndVelocity.z;
        if (fluidMeltFraction < 0.05f && surfaceIceCoverFraction < 0.85f &&
            (fluidDepthMeters > 0.01f || fluidPresenceWeight > 0.05f) &&
            std::isfinite(vertex.chartPositionAndDepthMeters.y)) {
            grid.elevationMeters[nodeIndex] = vertex.chartPositionAndDepthMeters.y;
            grid.hasWater[nodeIndex] = 1U;
            grid.anyLiquidWater = true;
            ++liquidWaterNodeCount;
        }
    }
    if (!grid.anyLiquidWater || liquidWaterNodeCount == surfaceNodeCount ||
        tileEdgeMeters > capillaryDilationMaximumTileEdgeMeters) {
        return grid;
    }

    constexpr int gridSide = static_cast<int>(archetypeFluid::archetypeFluidGridPointsPerSide);
    for (int dilationPass = 0; dilationPass < 2; ++dilationPass) {
        const auto sourceElevation = grid.elevationMeters;
        const auto sourceHasWater = grid.hasWater;
        for (int southIndex = 0; southIndex < gridSide; ++southIndex) {
            for (int eastIndex = 0; eastIndex < gridSide; ++eastIndex) {
                const std::size_t centerSlot =
                    static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(gridSide) +
                    static_cast<std::size_t>(eastIndex);
                if (sourceHasWater[centerSlot] != 0U) {
                    continue;
                }
                float neighborElevationSum = 0.0f;
                int neighborCount = 0;
                for (int offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
                    const int neighborSouth = southIndex + offsetSouth;
                    if (neighborSouth < 0 || neighborSouth >= gridSide) {
                        continue;
                    }
                    for (int offsetEast = -1; offsetEast <= 1; ++offsetEast) {
                        const int neighborEast = eastIndex + offsetEast;
                        if (neighborEast < 0 || neighborEast >= gridSide) {
                            continue;
                        }
                        const std::size_t neighborSlot =
                            static_cast<std::size_t>(neighborSouth) * static_cast<std::size_t>(gridSide) +
                            static_cast<std::size_t>(neighborEast);
                        if (sourceHasWater[neighborSlot] != 0U) {
                            neighborElevationSum += sourceElevation[neighborSlot];
                            ++neighborCount;
                        }
                    }
                }
                if (neighborCount > 0) {
                    grid.elevationMeters[centerSlot] = neighborElevationSum / static_cast<float>(neighborCount);
                    grid.hasWater[centerSlot] = 1U;
                }
            }
        }
    }
    return grid;
}

[[nodiscard]] inline bool sampleDilatedWaterSurfaceElevationMeters(const DilatedTileWaterSurfaceGrid& grid,
                                                                   const TerrainTileBoundsKey& boundsKey,
                                                                   float eastMeters, float southMeters,
                                                                   float& waterElevationMetersOut) noexcept {
    const float edgeMeters = std::max(static_cast<float>(boundsKey.edgeMeters), 1.0f);
    const float normalizedEast =
        std::clamp((eastMeters - static_cast<float>(boundsKey.westMeters)) / edgeMeters, 0.0f, 1.0f);
    const float normalizedSouth =
        std::clamp((southMeters - static_cast<float>(boundsKey.northMeters)) / edgeMeters, 0.0f, 1.0f);
    constexpr float maximumCellCoordinate = static_cast<float>(archetypeFluid::archetypeFluidCellsPerSide);
    const float gridCoordinateEast = normalizedEast * maximumCellCoordinate;
    const float gridCoordinateSouth = normalizedSouth * maximumCellCoordinate;
    const int baseEast =
        std::clamp(static_cast<int>(std::floor(gridCoordinateEast)), 0, static_cast<int>(maximumCellCoordinate) - 1);
    const int baseSouth =
        std::clamp(static_cast<int>(std::floor(gridCoordinateSouth)), 0, static_cast<int>(maximumCellCoordinate) - 1);
    const float fractionEast = std::clamp(gridCoordinateEast - static_cast<float>(baseEast), 0.0f, 1.0f);
    const float fractionSouth = std::clamp(gridCoordinateSouth - static_cast<float>(baseSouth), 0.0f, 1.0f);

    constexpr std::size_t gridSide = archetypeFluid::archetypeFluidGridPointsPerSide;
    const std::array<std::size_t, 4U> cornerSlots{
        static_cast<std::size_t>(baseSouth) * gridSide + static_cast<std::size_t>(baseEast),
        static_cast<std::size_t>(baseSouth) * gridSide + static_cast<std::size_t>(baseEast + 1),
        static_cast<std::size_t>(baseSouth + 1) * gridSide + static_cast<std::size_t>(baseEast),
        static_cast<std::size_t>(baseSouth + 1) * gridSide + static_cast<std::size_t>(baseEast + 1),
    };
    const std::array<float, 4U> cornerWeights{
        (1.0f - fractionEast) * (1.0f - fractionSouth),
        fractionEast * (1.0f - fractionSouth),
        (1.0f - fractionEast) * fractionSouth,
        fractionEast * fractionSouth,
    };

    float weightedElevationSum = 0.0f;
    float activeWeightSum = 0.0f;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        if (grid.hasWater[cornerSlots[cornerIndex]] != 0U) {
            weightedElevationSum += grid.elevationMeters[cornerSlots[cornerIndex]] * cornerWeights[cornerIndex];
            activeWeightSum += cornerWeights[cornerIndex];
        }
    }
    if (!(activeWeightSum > 1.0e-5f)) {
        return false;
    }
    waterElevationMetersOut = weightedElevationSum / activeWeightSum;
    return true;
}

inline void applyWaterContactProximityToPackedVertex(const DilatedTileWaterSurfaceGrid& waterGrid,
                                                     const TerrainTileBoundsKey& boundsKey, float eastMeters,
                                                     float elevationMeters, float southMeters,
                                                     float packedTemperatureWord, float packedAlbedoWord,
                                                     float& packedMaterialWordInOut) noexcept {
    float localWaterElevationMeters = 0.0f;
    if (!sampleDilatedWaterSurfaceElevationMeters(waterGrid, boundsKey, eastMeters, southMeters,
                                                  localWaterElevationMeters)) {
        return;
    }
    const float temperatureKelvin = world::unpackSurfaceTemperatureKelvinFromSafeFloat(packedTemperatureWord);
    const bool isMoltenPlate = world::unpackSurfaceMagmaMoltenPlateFlagFromSafeFloat(packedTemperatureWord);
    const float snowIceCover = world::unpackSurfaceSnowIceCoverFromSafeFloat(packedAlbedoWord);
    const float proximity = computeWaterContactProximityChannel(elevationMeters, localWaterElevationMeters,
                                                                temperatureKelvin, snowIceCover, isMoltenPlate);
    packedMaterialWordInOut = mergeWaterContactProximityIntoMaterialWord(packedMaterialWordInOut, proximity);
}

inline void applyFluidContactCapillaryBandToCdlodVertices(const TerrainTileBoundsKey& boundsKey,
                                                          const archetypeFluid::CompiledArchetypeFluidTile& fluidTile,
                                                          std::span<CdlodTerrainGpuVertex> vertices) noexcept {
    if (vertices.empty()) {
        return;
    }
    const DilatedTileWaterSurfaceGrid waterGrid = buildDilatedTileWaterSurfaceGrid(fluidTile, boundsKey.edgeMeters);
    if (!waterGrid.anyLiquidWater) {
        return;
    }
    for (CdlodTerrainGpuVertex& vertex : vertices) {
        applyWaterContactProximityToPackedVertex(
            waterGrid, boundsKey, vertex.positionAndCoarseElevation.x, vertex.positionAndCoarseElevation.y,
            vertex.positionAndCoarseElevation.z, vertex.packedMatterThermalAndAlbedo.y,
            vertex.packedMatterThermalAndAlbedo.z, vertex.packedMatterThermalAndAlbedo.x);
    }
}

inline void applyFluidContactCapillaryBandToVolumetricVertices(
    const TerrainTileBoundsKey& boundsKey, const archetypeFluid::CompiledArchetypeFluidTile& fluidTile,
    std::span<world::VolumetricTerrainGpuVertex> vertices) noexcept {
    if (vertices.empty()) {
        return;
    }
    const DilatedTileWaterSurfaceGrid waterGrid = buildDilatedTileWaterSurfaceGrid(fluidTile, boundsKey.edgeMeters);
    if (!waterGrid.anyLiquidWater) {
        return;
    }
    for (world::VolumetricTerrainGpuVertex& vertex : vertices) {
        applyWaterContactProximityToPackedVertex(
            waterGrid, boundsKey, vertex.positionChartAndPackedMaterial.x, vertex.positionChartAndPackedMaterial.y,
            vertex.positionChartAndPackedMaterial.z, vertex.octahedralNormalAndThermalAlbedo.z,
            vertex.octahedralNormalAndThermalAlbedo.w, vertex.positionChartAndPackedMaterial.w);
    }
}

} // namespace derivean::render::terrainTileManager::detail
