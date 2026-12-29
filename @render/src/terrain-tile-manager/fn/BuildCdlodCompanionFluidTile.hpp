#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::render::terrainTileManager::detail {

inline void populateCdlodCompanionFluidNode(
    const engine::terrainArchetypes::WorldArchetypeContext& context,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double eastMeters, double southMeters,
    std::uint32_t fluidEastIndex, std::uint32_t fluidSouthIndex,
    std::array<archetypeFluid::detail::SampledFluidNode, archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>&
        fluidNodesInOut,
    bool& anyFluidNodeInOut, float& minimumFluidIceCoverInOut) noexcept {
    using namespace engine::terrainArchetypes;
    const std::size_t fluidSlot = archetypeFluid::detail::fluidGridSlotIndex(fluidEastIndex, fluidSouthIndex);
    archetypeFluid::detail::SampledFluidNode& fluidNode = fluidNodesInOut[fluidSlot];
    fluidNode.eastMeters = eastMeters;
    fluidNode.southMeters = southMeters;
    fluidNode.terrainElevationMeters = context.solidSeabedElevationMeters;
    fluidNode.hasNearbyWaterSurface =
        context.hasNearbyWaterSurface && std::isfinite(context.waterSurfaceReferenceElevationMeters);
    fluidNode.waterSurfaceReferenceElevationMeters = fluidNode.hasNearbyWaterSurface
                                                         ? context.waterSurfaceReferenceElevationMeters
                                                         : context.solidSeabedElevationMeters;

    const bool hasLiquidWater = context.hasWater && context.waterDepthMeters >= liquidWaterMinimumDepthMeters;
    if (!hasLiquidWater) {
        fluidNode.fluidSurfaceElevationMeters = fluidNode.terrainElevationMeters;
        return;
    }

    const float seaIceFraction = static_cast<float>(std::clamp(context.surfaceIceFraction, 0.0, 1.0));
    const bool consolidatedIce = seaIceFraction >= archetypeFluid::archetypeFluidOpaqueConsolidatedIceThreshold;
    fluidNode.hasFluid = true;
    fluidNode.fluidSurfaceElevationMeters =
        consolidatedIce
            ? (context.waterSurfaceReferenceElevationMeters + std::max(0.0, context.seaIceFreeboardDeltaMeters))
            : context.waterSurfaceReferenceElevationMeters;
    fluidNode.fluidDepthMeters = std::max(0.0, context.waterDepthMeters);
    fluidNode.fluidTemperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin);
    fluidNode.fluidMeltFraction = 0.0f;
    fluidNode.coolingCrustSkinFraction = 0.0f;
    fluidNode.surfaceIceCoverFraction = seaIceFraction;
    fluidNode.flowVelocityMetersPerSecond = static_cast<float>(std::max(0.0, context.liveFlowVelocityMetersPerSecond));
    fluidNode.opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb;
    fluidNode.oceanSignificantWaveHeightMeters = std::max(0.0f, context.oceanSignificantWaveHeightMeters);
    fluidNode.oceanPeakWavePeriodSeconds = std::max(0.0f, context.oceanPeakWavePeriodSeconds);

    const glm::dvec3 waveDirectionWorld{
        context.oceanDominantWaveDirectionUnit.coordinateX,
        context.oceanDominantWaveDirectionUnit.coordinateY,
        context.oceanDominantWaveDirectionUnit.coordinateZ,
    };
    const double projectedEast = glm::dot(waveDirectionWorld, explorer.east);
    const double projectedSouth = glm::dot(waveDirectionWorld, explorer.south);
    const double projectedLength = std::hypot(projectedEast, projectedSouth);
    if (projectedLength > 1.0e-6) {
        fluidNode.dominantWaveDirectionChartEast = static_cast<float>(projectedEast / projectedLength);
        fluidNode.dominantWaveDirectionChartSouth = static_cast<float>(projectedSouth / projectedLength);
    }
    anyFluidNodeInOut = true;
    minimumFluidIceCoverInOut = std::min(minimumFluidIceCoverInOut, seaIceFraction);
}

inline void finalizeCdlodCompanionFluidTile(const TerrainTileBoundsKey& boundsKey, double planetRadiusMeters,
                                            std::array<archetypeFluid::detail::SampledFluidNode,
                                                       archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>& nodes,
                                            float maximumMeltFraction, float minimumIceCover,
                                            archetypeFluid::CompiledArchetypeFluidTile& fluidTileOut,
                                            glm::vec3& minimumCurvedInOut, glm::vec3& maximumCurvedInOut,
                                            bool& hasCurvedBoundsInOut) {
    using namespace archetypeFluid;
    const double edgeMeters = static_cast<double>(boundsKey.edgeMeters);
    const double nodeSpacingMeters = edgeMeters / static_cast<double>(archetypeFluidCellsPerSide);
    archetypeFluid::detail::resolveDryShorelineBorderNodes(nodes);
    fluidTileOut.vertices.resize(archetypeFluidVertexCountPerTile);

    double minimumFluidElevation = std::numeric_limits<double>::infinity();
    double maximumFluidElevation = -std::numeric_limits<double>::infinity();
    for (std::uint32_t southIndex = 0U; southIndex < archetypeFluidGridPointsPerSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < archetypeFluidGridPointsPerSide; ++eastIndex) {
            const std::size_t slot = archetypeFluid::detail::fluidGridSlotIndex(eastIndex, southIndex);
            const archetypeFluid::detail::SampledFluidNode& node = nodes[slot];
            const glm::vec3 chartNormal =
                archetypeFluid::detail::computeFluidChartNormal(nodes, eastIndex, southIndex, nodeSpacingMeters);
            minimumFluidElevation = std::min(minimumFluidElevation, node.fluidSurfaceElevationMeters);
            maximumFluidElevation = std::max(maximumFluidElevation, node.fluidSurfaceElevationMeters);
            fluidTileOut.vertices[slot] = archetypeFluid::detail::packArchetypeFluidGpuVertex(node, chartNormal);
        }
    }

    const float skirtDropMeters =
        static_cast<float>(std::clamp(edgeMeters * archetypeFluidSkirtDropEdgeFraction,
                                      archetypeFluidMinimumSkirtDropMeters, archetypeFluidMaximumSkirtDropMeters));
    for (std::uint32_t skirtOffset = 0U; skirtOffset < archetypeFluidPerimeterSkirtVertexCountPerTile; ++skirtOffset) {
        ArchetypeFluidGpuVertex skirtVertex =
            fluidTileOut.vertices[archetypeFluid::detail::fluidPerimeterSkirtTopGridSlot(skirtOffset)];
        skirtVertex.chartPositionAndDepthMeters.y -= skirtDropMeters;
        fluidTileOut.vertices[archetypeFluidSurfaceVertexCountPerTile + skirtOffset] = skirtVertex;
    }

    const bool isOpaqueFluidTile = (maximumMeltFraction > archetypeFluidOpaqueMeltThreshold) ||
                                   (minimumIceCover >= archetypeFluidOpaqueConsolidatedIceThreshold);
    fluidTileOut.passKind = isOpaqueFluidTile ? ArchetypeFluidPassKind::Opaque : ArchetypeFluidPassKind::Translucent;
    fluidTileOut.maximumMeltFraction = maximumMeltFraction;
    fluidTileOut.minimumIceCoverFraction = minimumIceCover;
    fluidTileOut.hasFluid = true;

    if (std::isfinite(minimumFluidElevation) && std::isfinite(maximumFluidElevation)) {
        const double minimumEast = static_cast<double>(boundsKey.westMeters);
        const double minimumSouth = static_cast<double>(boundsKey.northMeters);
        glm::vec3 fluidMinimumCurved{0.0f};
        glm::vec3 fluidMaximumCurved{0.0f};
        world::detail::expandBandBTileCurvedBounds(
            minimumEast, minimumEast + edgeMeters, minimumSouth, minimumSouth + edgeMeters, minimumFluidElevation - 2.0,
            maximumFluidElevation + 2.0, planetRadiusMeters, fluidMinimumCurved, fluidMaximumCurved);
        if (!hasCurvedBoundsInOut) {
            minimumCurvedInOut = fluidMinimumCurved;
            maximumCurvedInOut = fluidMaximumCurved;
            hasCurvedBoundsInOut = true;
        } else {
            minimumCurvedInOut = glm::min(minimumCurvedInOut, fluidMinimumCurved);
            maximumCurvedInOut = glm::max(maximumCurvedInOut, fluidMaximumCurved);
        }
    }
}

} // namespace derivean::render::terrainTileManager::detail
