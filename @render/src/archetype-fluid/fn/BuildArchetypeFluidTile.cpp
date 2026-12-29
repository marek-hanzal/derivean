#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid {

CompiledArchetypeFluidTile buildArchetypeFluidTile(const ArchetypeFluidTileKey& tileKey,
                                                   const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   const engine::surfaceExplorer::SurfaceRelief& relief,
                                                   double planetRadiusMeters,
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
    // Use LOD-independent canonical filter width and detail budget for FluidChannel queries so shared border vertices
    // between adjacent fine and coarse tiles evaluate bitwise-identical still-water elevation, depth, and wave state.
    const double filterWidthMeters = archetypeFluidCanonicalFilterWidthMeters;
    const engine::terrainArchetypes::ArchetypeDetailBudget detailBudget{.detailBudget = 1.0};
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};

    std::array<detail::SampledFluidNode, archetypeFluidVertexCountPerTile> nodes{};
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
            double continuousElevationMeters = 0.0;
            const engine::surfaceExplorer::SurfaceMaterialSample materialSample =
                engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    relief, surfaceDirectionUnit, triangleHint, &continuousElevationMeters, nullptr, nullptr, false,
                    nullptr, filterWidthMeters);

            const core::Vector3Double unitDirection{surfaceDirectionUnit.x, surfaceDirectionUnit.y,
                                                    surfaceDirectionUnit.z};
            engine::terrainArchetypes::WorldArchetypeContext worldContext =
                engine::terrainArchetypes::buildWorldArchetypeContextFromSurfaceMaterialSample(
                    materialSample, unitDirection, planetRadiusMeters);
            worldContext.planetSeed = relief.planetaryCells->planetSeed;
            worldContext.sourceRevision = relief.sourceMatterRevision;
            if (!materialSample.oceanSurfaceDecomposition.hasWater && std::isfinite(continuousElevationMeters)) {
                worldContext.elevationMeters = continuousElevationMeters;
                worldContext.worldPositionMeters = {
                    unitDirection.coordinateX * (planetRadiusMeters + continuousElevationMeters),
                    unitDirection.coordinateY * (planetRadiusMeters + continuousElevationMeters),
                    unitDirection.coordinateZ * (planetRadiusMeters + continuousElevationMeters),
                };
            }

            const engine::terrainArchetypes::ArchetypeCompositeSample compositeSample =
                engine::terrainArchetypes::evaluateArchetypeHierarchy(
                    worldContext.worldPositionMeters, worldContext, liveEvents, detailBudget, debugSettings);
            const engine::terrainArchetypes::ArchetypeFluidSample& fluidSample = compositeSample.fluid;

            detail::SampledFluidNode& node = nodes[detail::fluidGridSlotIndex(eastIndex, southIndex)];
            node.eastMeters = eastMeters;
            node.southMeters = southMeters;
            const auto& ocean = materialSample.oceanSurfaceDecomposition;
            const double bedElevationMeters =
                ocean.hasWater && std::isfinite(ocean.solidBedElevationMeters)
                    ? ocean.solidBedElevationMeters
                    : (std::isfinite(continuousElevationMeters) ? continuousElevationMeters : worldContext.elevationMeters);
            node.terrainElevationMeters = bedElevationMeters;
            node.hasNearbyWaterSurface = ocean.hasNearbyWaterSurface && std::isfinite(ocean.waterSurfaceReferenceElevationMeters);
            node.waterSurfaceReferenceElevationMeters =
                node.hasNearbyWaterSurface ? ocean.waterSurfaceReferenceElevationMeters : bedElevationMeters;

            const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > archetypeFluidOpaqueMeltThreshold;
            const bool hasConsolidatedSeaIce =
                !isOpaqueMeltFluid && ocean.hasWater &&
                fluidSample.surfaceIceCoverFraction >= archetypeFluidOpaqueConsolidatedIceThreshold;
            // Anchor liquid ocean surfaces on the wave-free equilibrium reference elevation so adjacent tiles cached
            // at different times share bitwise-identical base elevations while the vertex shader applies live 3D JONSWAP waves.
            const double resolvedFluidElevationMeters =
                (!isOpaqueMeltFluid && ocean.hasWater && std::isfinite(ocean.waterSurfaceReferenceElevationMeters))
                    ? (hasConsolidatedSeaIce
                           ? (ocean.waterSurfaceReferenceElevationMeters + std::max(0.0, ocean.seaIceFreeboardDeltaMeters))
                           : ocean.waterSurfaceReferenceElevationMeters)
                    : fluidSample.fluidSurfaceElevationMeters;
            const double resolvedFluidDepthMeters =
                (!isOpaqueMeltFluid && ocean.hasWater && ocean.planetaryWaterDepthMeters > 0.0)
                    ? ocean.planetaryWaterDepthMeters
                    : std::max(0.0, fluidSample.fluidDepthMeters);

            // Skip coplanar opaque melt sheets where VolumeChannel already owns the solid/molten crust surface so
            // Band A/B and TileFluidRenderer never z-fight; emit fluid whenever a true fluid surface sits above bed.
            const bool emitFluidSurfaceNode =
                fluidSample.hasFluid && (!isOpaqueMeltFluid || resolvedFluidElevationMeters > bedElevationMeters + 0.05);
            if (emitFluidSurfaceNode) {
                anyFluidNode = true;
                node.hasFluid = true;
                node.fluidSurfaceElevationMeters = resolvedFluidElevationMeters;
                node.fluidDepthMeters = resolvedFluidDepthMeters;
                node.fluidTemperatureKelvin = fluidSample.fluidTemperatureKelvin;
                node.fluidMeltFraction = std::clamp(fluidSample.fluidMeltFraction, 0.0f, 1.0f);
                node.coolingCrustSkinFraction = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
                node.surfaceIceCoverFraction = std::clamp(
                    std::max(fluidSample.surfaceIceCoverFraction, ocean.seaIceConcentrationFraction), 0.0f, 1.0f);
                node.flowVelocityMetersPerSecond = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
                node.opticalAbsorptionRgb = fluidSample.opticalAbsorptionRgb;
                if (!isOpaqueMeltFluid && ocean.hasWater) {
                    node.oceanSignificantWaveHeightMeters = std::max(0.0f, ocean.oceanSignificantWaveHeightMeters);
                    node.oceanPeakWavePeriodSeconds = std::max(0.0f, ocean.oceanPeakWavePeriodSeconds);
                    const glm::dvec3 worldWaveDirection{ocean.oceanDominantWaveDirectionUnit};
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

    const bool isOpaqueFluidTile = (maximumMeltFraction > archetypeFluidOpaqueMeltThreshold) ||
                                   (minimumFluidIceCover >= archetypeFluidOpaqueConsolidatedIceThreshold);
    compiled.passKind = isOpaqueFluidTile ? ArchetypeFluidPassKind::Opaque : ArchetypeFluidPassKind::Translucent;
    compiled.maximumMeltFraction = maximumMeltFraction;
    compiled.minimumIceCoverFraction = minimumFluidIceCover;
    compiled.hasFluid = true;
    return compiled;
}

} // namespace derivean::render::archetypeFluid
