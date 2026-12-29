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
    const double filterWidthMeters = std::max(0.25, nodeSpacingMeters);
    const engine::terrainArchetypes::ArchetypeDetailBudget detailBudget{
        .detailBudget = std::clamp(8.0 / std::max(nodeSpacingMeters, 1.0), 0.0, 1.0),
    };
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
            const double bedElevationMeters =
                std::isfinite(continuousElevationMeters) ? continuousElevationMeters : worldContext.elevationMeters;
            node.terrainElevationMeters = bedElevationMeters;
            const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > archetypeFluidOpaqueMeltThreshold;
            const auto& ocean = materialSample.oceanSurfaceDecomposition;
            const bool hasConsolidatedSeaIce =
                !isOpaqueMeltFluid && ocean.hasWater &&
                fluidSample.surfaceIceCoverFraction >= archetypeFluidOpaqueConsolidatedIceThreshold;
            const double resolvedFluidElevationMeters =
                hasConsolidatedSeaIce
                    ? (ocean.waterSurfaceReferenceElevationMeters + std::max(0.0, ocean.seaIceFreeboardDeltaMeters))
                    : fluidSample.fluidSurfaceElevationMeters;
            // Skip coplanar opaque melt sheets where VolumeChannel already owns the solid/molten crust surface so
            // Band A/B and TileFluidRenderer never z-fight; emit fluid whenever a true fluid surface sits above bed.
            const bool emitFluidSurfaceNode =
                fluidSample.hasFluid && (!isOpaqueMeltFluid || resolvedFluidElevationMeters > bedElevationMeters + 0.05);
            if (emitFluidSurfaceNode) {
                anyFluidNode = true;
                node.hasFluid = true;
                node.fluidSurfaceElevationMeters = resolvedFluidElevationMeters;
                node.fluidDepthMeters = std::max(0.0, fluidSample.fluidDepthMeters);
                node.fluidTemperatureKelvin = fluidSample.fluidTemperatureKelvin;
                node.fluidMeltFraction = std::clamp(fluidSample.fluidMeltFraction, 0.0f, 1.0f);
                node.coolingCrustSkinFraction = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
                node.surfaceIceCoverFraction = std::clamp(fluidSample.surfaceIceCoverFraction, 0.0f, 1.0f);
                node.flowVelocityMetersPerSecond = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
                node.opticalAbsorptionRgb = fluidSample.opticalAbsorptionRgb;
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
    detail::emitStitchedFluidIndices(nodes, tileKey.coarseEdgesMask, compiled.paddedIndices);
    if (compiled.paddedIndices.size() < 3U) {
        compiled.paddedIndices.clear();
        return compiled;
    }

    compiled.triangleIndexCount = static_cast<std::uint32_t>(compiled.paddedIndices.size());
    if ((compiled.paddedIndices.size() & 1U) != 0U) {
        compiled.paddedIndices.push_back(0U);
    }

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
