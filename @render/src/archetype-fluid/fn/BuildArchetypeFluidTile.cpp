#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid {

CompiledArchetypeFluidTile buildArchetypeFluidTile(
    const ArchetypeFluidTileKey& tileKey, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const engine::terrainArchetypes::ArchetypeDebugSettings& debugSettings) {
    CompiledArchetypeFluidTile compiled{.key = tileKey};
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0) ||
        tileKey.edgeMeters <= 0) {
        return compiled;
    }

    const double originEastMeters = static_cast<double>(tileKey.westMeters);
    const double originSouthMeters = static_cast<double>(tileKey.northMeters);
    const double edgeMeters = static_cast<double>(tileKey.edgeMeters);
    const double nodeSpacingMeters = edgeMeters / static_cast<double>(archetypeFluidCellsPerSide);
    // Use LOD-independent canonical detail budget for FluidChannel queries so shared border vertices between adjacent
    // fine and coarse tiles evaluate bitwise-identical still-water elevation, depth, and wave state.
    const engine::terrainArchetypes::ArchetypeDetailBudget detailBudget{.detailBudget = 1.0};
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};
    engine::terrainArchetypes::ArchetypeDebugSettings fluidOnlyDebugSettings = debugSettings;
    fluidOnlyDebugSettings.enableMicroLayer = false;
    fluidOnlyDebugSettings.enableInstanceChannel = false;

    std::array<detail::SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile> nodes{};
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    bool anyFluidNode = false;
    float maximumMeltFraction = 0.0f;
    float minimumFluidIceCover = 1.0f;

    for (std::uint32_t southIndex = 0U; southIndex < archetypeFluidGridPointsPerSide; ++southIndex) {
        const double southMeters = originSouthMeters + static_cast<double>(southIndex) * nodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < archetypeFluidGridPointsPerSide; ++eastIndex) {
            const double eastMeters = originEastMeters + static_cast<double>(eastIndex) * nodeSpacingMeters;
            const glm::dvec3 surfaceDirectionUnit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
                explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
            const core::Vector3Double unitDirection{surfaceDirectionUnit.x, surfaceDirectionUnit.y,
                                                    surfaceDirectionUnit.z};

            const engine::terrainArchetypes::WorldArchetypeContext worldContext =
                engine::terrainArchetypes::sampleWorldArchetypeContextDirect(relief, unitDirection, planetRadiusMeters,
                                                                             triangleHint, liveEvents);

            const engine::terrainArchetypes::ArchetypeCompositeSample compositeSample =
                engine::terrainArchetypes::evaluateArchetypeHierarchy(worldContext.worldPositionMeters, worldContext,
                                                                      liveEvents, detailBudget, fluidOnlyDebugSettings);
            const engine::terrainArchetypes::ArchetypeFluidSample& fluidSample = compositeSample.fluid;

            detail::SampledFluidNode& node = nodes[detail::fluidGridSlotIndex(eastIndex, southIndex)];
            node.eastMeters = eastMeters;
            node.southMeters = southMeters;
            const double bedElevationMeters = worldContext.solidSeabedElevationMeters;
            node.terrainElevationMeters = bedElevationMeters;
            node.hasNearbyWaterSurface =
                worldContext.hasNearbyWaterSurface && std::isfinite(worldContext.waterSurfaceReferenceElevationMeters);
            node.waterSurfaceReferenceElevationMeters =
                node.hasNearbyWaterSurface ? worldContext.waterSurfaceReferenceElevationMeters : bedElevationMeters;

            const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > archetypeFluidOpaqueMeltThreshold;
            const bool hasConsolidatedSeaIce =
                !isOpaqueMeltFluid && worldContext.hasWater &&
                fluidSample.surfaceIceCoverFraction >= archetypeFluidOpaqueConsolidatedIceThreshold;
            // Anchor liquid ocean surfaces on the wave-free equilibrium reference elevation so adjacent tiles cached
            // at different times share bitwise-identical base elevations while the vertex shader applies live 3D
            // JONSWAP waves.
            const double resolvedFluidElevationMeters =
                (!isOpaqueMeltFluid && worldContext.hasWater &&
                 std::isfinite(worldContext.waterSurfaceReferenceElevationMeters))
                    ? (hasConsolidatedSeaIce ? (worldContext.waterSurfaceReferenceElevationMeters +
                                                std::max(0.0, worldContext.seaIceFreeboardDeltaMeters))
                                             : worldContext.waterSurfaceReferenceElevationMeters)
                    : fluidSample.fluidSurfaceElevationMeters;
            const double resolvedFluidDepthMeters =
                (!isOpaqueMeltFluid && worldContext.hasWater && worldContext.waterDepthMeters > 0.0)
                    ? worldContext.waterDepthMeters
                    : std::max(0.0, fluidSample.fluidDepthMeters);

            // Skip coplanar opaque melt sheets where VolumeChannel already owns the solid/molten crust surface so
            // Band A/B and TileFluidRenderer never z-fight; emit fluid whenever a true fluid surface sits above bed.
            const bool emitFluidSurfaceNode =
                fluidSample.hasFluid &&
                (!isOpaqueMeltFluid || resolvedFluidElevationMeters > bedElevationMeters + 0.05);
            if (emitFluidSurfaceNode) {
                anyFluidNode = true;
                node.hasFluid = true;
                node.fluidSurfaceElevationMeters = resolvedFluidElevationMeters;
                node.fluidDepthMeters = resolvedFluidDepthMeters;
                node.fluidTemperatureKelvin = fluidSample.fluidTemperatureKelvin;
                node.fluidMeltFraction = std::clamp(fluidSample.fluidMeltFraction, 0.0f, 1.0f);
                node.coolingCrustSkinFraction = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
                node.surfaceIceCoverFraction = std::clamp(
                    std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(worldContext.surfaceIceFraction)),
                    0.0f, 1.0f);
                node.flowVelocityMetersPerSecond = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
                node.opticalAbsorptionRgb = fluidSample.opticalAbsorptionRgb;
                if (!isOpaqueMeltFluid && worldContext.hasWater) {
                    node.oceanSignificantWaveHeightMeters =
                        std::max(0.0f, worldContext.oceanSignificantWaveHeightMeters);
                    node.oceanPeakWavePeriodSeconds = std::max(0.0f, worldContext.oceanPeakWavePeriodSeconds);
                    const glm::dvec3 worldWaveDirection{
                        worldContext.oceanDominantWaveDirectionUnit.coordinateX,
                        worldContext.oceanDominantWaveDirectionUnit.coordinateY,
                        worldContext.oceanDominantWaveDirectionUnit.coordinateZ,
                    };
                    const double projectedEast = glm::dot(worldWaveDirection, explorer.east);
                    const double projectedSouth = glm::dot(worldWaveDirection, explorer.south);
                    const double projectedLength = std::hypot(projectedEast, projectedSouth);
                    if (projectedLength > 1.0e-6) {
                        node.dominantWaveDirectionChartEast = static_cast<float>(projectedEast / projectedLength);
                        node.dominantWaveDirectionChartSouth = static_cast<float>(projectedSouth / projectedLength);
                    }
                }
                maximumMeltFraction = std::max(maximumMeltFraction, node.fluidMeltFraction);
                minimumFluidIceCover = std::min(minimumFluidIceCover, node.surfaceIceCoverFraction);
            } else {
                node.fluidSurfaceElevationMeters = node.terrainElevationMeters;
            }
        }
    }

    if (!anyFluidNode) {
        return compiled;
    }

    detail::resolveDryShorelineBorderNodes(nodes);

    compiled.vertices.resize(archetypeFluidVertexCountPerTile);
    for (std::uint32_t southIndex = 0U; southIndex < archetypeFluidGridPointsPerSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < archetypeFluidGridPointsPerSide; ++eastIndex) {
            const std::size_t slot = detail::fluidGridSlotIndex(eastIndex, southIndex);
            const detail::SampledFluidNode& node = nodes[slot];
            const glm::vec3 chartNormal =
                detail::computeFluidChartNormal(nodes, eastIndex, southIndex, nodeSpacingMeters);
            compiled.vertices[slot] = ArchetypeFluidGpuVertex{
                .chartPositionAndDepthMeters = {static_cast<float>(node.eastMeters),
                                                static_cast<float>(node.fluidSurfaceElevationMeters),
                                                static_cast<float>(node.southMeters),
                                                static_cast<float>(node.fluidDepthMeters)},
                .chartNormalAndTemperatureKelvin = {chartNormal.x, chartNormal.y, chartNormal.z,
                                                    node.fluidTemperatureKelvin},
                .meltIcePresenceAndVelocity = {node.fluidMeltFraction, node.surfaceIceCoverFraction,
                                               node.hasFluid ? 1.0f : 0.0f, node.flowVelocityMetersPerSecond},
                .opticalAbsorptionAndCrustSkin = {node.opticalAbsorptionRgb.r, node.opticalAbsorptionRgb.g,
                                                  node.opticalAbsorptionRgb.b, node.coolingCrustSkinFraction},
                .oceanWaveStateAndDirectionChart = {node.oceanSignificantWaveHeightMeters,
                                                    node.oceanPeakWavePeriodSeconds,
                                                    node.dominantWaveDirectionChartEast,
                                                    node.dominantWaveDirectionChartSouth},
            };
        }
    }

    // Append 64 clockwise downward perimeter skirt vertices copying top border attributes identically while dropping
    // chart elevation by skirtDropMeters so curved gnomonic, 4:1 fallback, and 3D wave boundaries stay 100% watertight.
    const float skirtDropMeters =
        static_cast<float>(std::clamp(edgeMeters * archetypeFluidSkirtDropEdgeFraction,
                                      archetypeFluidMinimumSkirtDropMeters, archetypeFluidMaximumSkirtDropMeters));
    for (std::uint32_t skirtOffset = 0U; skirtOffset < archetypeFluidPerimeterSkirtVertexCountPerTile; ++skirtOffset) {
        const std::size_t topSlot = detail::fluidPerimeterSkirtTopGridSlot(skirtOffset);
        ArchetypeFluidGpuVertex skirtVertex = compiled.vertices[topSlot];
        skirtVertex.chartPositionAndDepthMeters.y -= skirtDropMeters;
        compiled.vertices[archetypeFluidSurfaceVertexCountPerTile + skirtOffset] = skirtVertex;
    }

    const bool isOpaqueFluidTile = (maximumMeltFraction > archetypeFluidOpaqueMeltThreshold) ||
                                   (minimumFluidIceCover >= archetypeFluidOpaqueConsolidatedIceThreshold);
    compiled.passKind = isOpaqueFluidTile ? ArchetypeFluidPassKind::Opaque : ArchetypeFluidPassKind::Translucent;
    compiled.maximumMeltFraction = maximumMeltFraction;
    compiled.minimumIceCoverFraction = minimumFluidIceCover;
    compiled.hasFluid = true;
    return compiled;
}

} // namespace derivean::render::archetypeFluid
