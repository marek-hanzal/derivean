#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::int32_t volumetricWaterSurfaceHorizontalReachBricks = 2;
inline constexpr double volumetricWaterSurfaceCellSpacingMeters = 1.0;

namespace detail {

struct VolumetricWaterSurfaceSampleCorner {
    double solidBedElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
    bool hasLiquidWater = false;
};

[[nodiscard]] inline VolumetricWaterSurfaceSampleCorner sampleVolumetricWaterSurfaceCorner(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
    const LocalSurfaceFlowSnapshot* activeFlow, bool sampleLiveSurfaceFlow, double radiusMeters, double chartEastMeters,
    double chartSouthMeters, std::uint32_t& delaunayHintInOut) noexcept {
    const glm::dvec3 unitDirection = glm::normalize(
        surfaceDirectionToWorld(explorer, {chartEastMeters / radiusMeters, 1.0, chartSouthMeters / radiusMeters}));
    double surfaceElevationMeters = 0.0;
    SurfaceMaterialSample sample = samplePlanetarySurfaceWithHint(planetary, unitDirection, delaunayHintInOut,
                                                                  &surfaceElevationMeters, nullptr, nullptr, true);
    if (activeFlow != nullptr && sampleLiveSurfaceFlow) {
        const bool applyFlowOverlay = activeFlow->fluidKind == SurfaceFlowFluidKind::Water ||
                                      sampleLocalSurfaceFlowMagmaThicknessMeters(*activeFlow, unitDirection) >
                                          localSurfaceFlowMagmaPresenceThresholdMeters;
        if (applyFlowOverlay) {
            static_cast<void>(applyLocalSurfaceFlowOverlayToSurfaceSample(*activeFlow, unitDirection,
                                                                          volumetricWaterSurfaceCellSpacingMeters,
                                                                          false, sample, surfaceElevationMeters));
        }
    }
    static_cast<void>(
        applyLiveSurfaceEditLedgersToSample(relief, unitDirection, true, sample, surfaceElevationMeters, true));
    const auto& ocean = sample.oceanSurfaceDecomposition;
    const bool isConsolidatedSeaIce =
        ocean.hasWater && ocean.seaIceBlendWeight >= surfaceVolumetricTerrain::volumetricConsolidatedSeaIceThreshold;
    const bool hasLiquidWater = ocean.hasWater && !isConsolidatedSeaIce;
    const double liquidWaveDisplacementMeters =
        std::isfinite(ocean.liquidWaveDisplacementMeters) ? ocean.liquidWaveDisplacementMeters : 0.0;
    const double waterSurfaceElevationMeters =
        ocean.waterSurfaceReferenceElevationMeters + liquidWaveDisplacementMeters;
    const double solidSupportElevationMeters = hasLiquidWater ? ocean.solidBedElevationMeters : surfaceElevationMeters;
    return VolumetricWaterSurfaceSampleCorner{
        .solidBedElevationMeters = solidSupportElevationMeters,
        .waterSurfaceElevationMeters = waterSurfaceElevationMeters,
        .hasLiquidWater = hasLiquidWater && std::isfinite(waterSurfaceElevationMeters),
    };
}

} // namespace detail

// Builds a static Jolt MeshShape covering only open liquid-water cells (excluding consolidated sea ice and dry rock)
// over the local volumetric collision neighborhood, intersecting coastal cliffs and overhangs horizontally at sea
// level.
[[nodiscard]] inline JPH::RefConst<JPH::Shape> buildVolumetricWaterSurfaceCollisionShape(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, const LocalSurfaceFlowSnapshot* activeFlow,
    bool sampleLiveSurfaceFlow, double radiusMeters, double originEastMeters, double originSouthMeters) {
    if (!relief.planetaryCells) {
        return nullptr;
    }
    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    constexpr std::int32_t brickEdgeSigned =
        static_cast<std::int32_t>(surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
    constexpr std::int32_t patchWidthBricks = 2 * volumetricWaterSurfaceHorizontalReachBricks + 1;
    constexpr std::size_t gridSideCells = static_cast<std::size_t>(
        static_cast<double>(patchWidthBricks * brickEdgeSigned) / volumetricWaterSurfaceCellSpacingMeters);
    constexpr std::size_t gridSideVertices = gridSideCells + 1U;

    std::array<detail::VolumetricWaterSurfaceSampleCorner, gridSideVertices * gridSideVertices> corners{};
    std::uint32_t delaunayHint = invalidDelaunayTriangleHint;
    bool anyLiquidWaterCorner = false;
    for (std::size_t southIndex = 0U; southIndex < gridSideVertices; ++southIndex) {
        const double chartSouthMeters =
            originSouthMeters + static_cast<double>(southIndex) * volumetricWaterSurfaceCellSpacingMeters;
        for (std::size_t eastIndex = 0U; eastIndex < gridSideVertices; ++eastIndex) {
            const double chartEastMeters =
                originEastMeters + static_cast<double>(eastIndex) * volumetricWaterSurfaceCellSpacingMeters;
            const auto corner = detail::sampleVolumetricWaterSurfaceCorner(
                explorer, relief, planetary, activeFlow, sampleLiveSurfaceFlow, radiusMeters, chartEastMeters,
                chartSouthMeters, delaunayHint);
            anyLiquidWaterCorner = anyLiquidWaterCorner || corner.hasLiquidWater;
            corners[southIndex * gridSideVertices + eastIndex] = corner;
        }
    }
    if (!anyLiquidWaterCorner) {
        return nullptr;
    }

    JPH::VertexList localVertices;
    JPH::IndexedTriangleList localTriangles;
    localVertices.reserve(gridSideCells * gridSideCells * 4U);
    localTriangles.reserve(gridSideCells * gridSideCells * 2U);
    for (std::size_t southCell = 0U; southCell < gridSideCells; ++southCell) {
        for (std::size_t eastCell = 0U; eastCell < gridSideCells; ++eastCell) {
            const std::array<const detail::VolumetricWaterSurfaceSampleCorner*, 4U> quadCorners{{
                &corners[southCell * gridSideVertices + eastCell],
                &corners[southCell * gridSideVertices + eastCell + 1U],
                &corners[(southCell + 1U) * gridSideVertices + eastCell],
                &corners[(southCell + 1U) * gridSideVertices + eastCell + 1U],
            }};
            double wetElevationSumMeters = 0.0;
            int wetCornerCount = 0;
            for (const auto* corner : quadCorners) {
                if (corner->hasLiquidWater) {
                    wetElevationSumMeters += corner->waterSurfaceElevationMeters;
                    ++wetCornerCount;
                }
            }
            if (wetCornerCount == 0) {
                continue;
            }
            const double averageWaterElevationMeters = wetElevationSumMeters / static_cast<double>(wetCornerCount);
            const auto resolveCornerElevationMeters = [&](const detail::VolumetricWaterSurfaceSampleCorner& corner) {
                return corner.hasLiquidWater ? corner.waterSurfaceElevationMeters
                                             : std::min(averageWaterElevationMeters, corner.solidBedElevationMeters);
            };
            const float localEastZero =
                static_cast<float>(static_cast<double>(eastCell) * volumetricWaterSurfaceCellSpacingMeters);
            const float localEastOne =
                static_cast<float>(static_cast<double>(eastCell + 1U) * volumetricWaterSurfaceCellSpacingMeters);
            const float localSouthZero =
                static_cast<float>(static_cast<double>(southCell) * volumetricWaterSurfaceCellSpacingMeters);
            const float localSouthOne =
                static_cast<float>(static_cast<double>(southCell + 1U) * volumetricWaterSurfaceCellSpacingMeters);
            const JPH::uint32 baseVertexIndex = static_cast<JPH::uint32>(localVertices.size());
            localVertices.emplace_back(
                localEastZero, static_cast<float>(resolveCornerElevationMeters(*quadCorners[0U])), localSouthZero);
            localVertices.emplace_back(localEastOne, static_cast<float>(resolveCornerElevationMeters(*quadCorners[1U])),
                                       localSouthZero);
            localVertices.emplace_back(
                localEastZero, static_cast<float>(resolveCornerElevationMeters(*quadCorners[2U])), localSouthOne);
            localVertices.emplace_back(localEastOne, static_cast<float>(resolveCornerElevationMeters(*quadCorners[3U])),
                                       localSouthOne);
            localTriangles.emplace_back(baseVertexIndex, baseVertexIndex + 2U, baseVertexIndex + 1U);
            localTriangles.emplace_back(baseVertexIndex + 1U, baseVertexIndex + 2U, baseVertexIndex + 3U);
        }
    }
    if (localTriangles.empty()) {
        return nullptr;
    }
    const auto createdShape = JPH::MeshShapeSettings(localVertices, localTriangles).Create();
    if (createdShape.HasError()) {
        throw std::runtime_error(createdShape.GetError().c_str());
    }
    return createdShape.Get();
}

} // namespace derivean::engine::surfaceExplorer
