#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "archetype-fluid/fn/PopulateArchetypeFluidNode.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "terrain-tile-manager/fn/ApplyFluidContactCapillaryBand.hpp"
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
    const engine::terrainArchetypes::RegionalArchetypeWeights& regionalWeights, double sculptedTerrainElevationMeters,
    std::int32_t tileEdgeMeters, const engine::surfaceExplorer::SurfaceExplorer& explorer, double eastMeters,
    double southMeters, std::uint32_t fluidEastIndex, std::uint32_t fluidSouthIndex,
    std::array<archetypeFluid::detail::SampledFluidNode, archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>&
        fluidNodesInOut,
    bool& anyFluidNodeInOut, float& minimumFluidIceCoverInOut,
    const engine::terrainArchetypes::ArchetypeCachedPointSample* cachedPoint = nullptr) noexcept {
    using namespace engine::terrainArchetypes;
    const std::size_t fluidSlot = archetypeFluid::detail::fluidGridSlotIndex(fluidEastIndex, fluidSouthIndex);
    archetypeFluid::detail::SampledFluidNode& fluidNode = fluidNodesInOut[fluidSlot];
    ArchetypeFluidSample fluidSample{.isFallback = regionalWeights.isFallback};
    if (context.hasWater && context.waterDepthMeters >= liquidWaterMinimumDepthMeters) {
        fluidSample = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = context.waterSurfaceReferenceElevationMeters,
            .fluidDepthMeters = std::max(0.0, context.waterDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin),
            .fluidMeltFraction = 0.0f,
            .coolingCrustSkinFraction = 0.0f,
            .surfaceIceCoverFraction = static_cast<float>(std::clamp(context.surfaceIceFraction, 0.0, 1.0)),
            .flowVelocityMetersPerSecond = static_cast<float>(std::max(0.0, context.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb,
            .isFallback = false,
        };
    } else if (!context.hasWater && regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights)) {
        fluidSample = evaluateTerrestrialArchetypeFluidFromCachedPoint(
            context.worldPositionMeters, context, regionalWeights,
            archetypeFluid::archetypeFluidCanonicalFilterWidthMeters, tileEdgeMeters, cachedPoint);
    }
    float unusedMaximumMeltFraction = 0.0f;
    archetypeFluid::detail::populateSampledFluidNode(
        context, fluidSample, context.hasWater ? context.solidSeabedElevationMeters : sculptedTerrainElevationMeters,
        explorer, eastMeters, southMeters, fluidNode, anyFluidNodeInOut, unusedMaximumMeltFraction,
        minimumFluidIceCoverInOut);
}

inline void finalizeCdlodCompanionFluidTile(const TerrainTileBoundsKey& boundsKey, double planetRadiusMeters,
                                            std::array<archetypeFluid::detail::SampledFluidNode,
                                                       archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>& nodes,
                                            float maximumMeltFraction, float minimumIceCover,
                                            archetypeFluid::CompiledArchetypeFluidTile& fluidTileOut,
                                            glm::vec3& minimumCurvedInOut, glm::vec3& maximumCurvedInOut,
                                            bool& hasCurvedBoundsInOut,
                                            std::span<CdlodTerrainGpuVertex> solidVertices = {}) {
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
    applyFluidContactCapillaryBandToCdlodVertices(boundsKey, fluidTileOut, solidVertices);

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
