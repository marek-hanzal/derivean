#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "archetype-fluid/fn/PopulateArchetypeFluidNode.hpp"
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
    // Use LOD-independent canonical ArchetypeLodContext for FluidChannel queries so shared border vertices between
    // adjacent fine and coarse tiles evaluate bitwise-identical still-water elevation, depth, and wave state.
    const engine::terrainArchetypes::ArchetypeLodContext lodContext{
        .lodLevel = 0U,
        .tileEdgeMeters = edgeMeters,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = archetypeFluidCanonicalFilterWidthMeters,
        .metersPerPixel = 0.05,
    };
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};
    engine::terrainArchetypes::ArchetypeDebugSettings fluidOnlyDebugSettings = debugSettings;
    fluidOnlyDebugSettings.enableMicroLayer = false;
    fluidOnlyDebugSettings.enableInstanceChannel = false;

    thread_local std::array<detail::SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile> nodes{};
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
                                                                      liveEvents, lodContext, fluidOnlyDebugSettings);
            const double sculptedElevationMeters =
                (!worldContext.hasWater && !compositeSample.volume.isFallbackGrey)
                    ? (worldContext.elevationMeters - compositeSample.volume.signedDistanceMeters)
                    : worldContext.solidSeabedElevationMeters;

            detail::SampledFluidNode& node = nodes[detail::fluidGridSlotIndex(eastIndex, southIndex)];
            detail::populateSampledFluidNode(worldContext, compositeSample.fluid, sculptedElevationMeters, explorer,
                                             eastMeters, southMeters, node, anyFluidNode, maximumMeltFraction,
                                             minimumFluidIceCover);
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
            compiled.vertices[slot] = detail::packArchetypeFluidGpuVertex(node, chartNormal);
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
