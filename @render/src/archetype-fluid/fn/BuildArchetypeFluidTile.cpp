#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "archetype-fluid/fn/PopulateArchetypeFluidNode.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid {
namespace {

void evaluateFastArchetypeFluidNodeInputs(const engine::terrainArchetypes::WorldArchetypeContext& worldContext,
                                          const engine::terrainArchetypes::RegionalArchetypeWeights& regionalWeights,
                                          std::int32_t tileEdgeMeters,
                                          const engine::terrainArchetypes::ArchetypeDebugSettings& debugSettings,
                                          engine::terrainArchetypes::ArchetypeFluidSample& fluidSampleOut,
                                          double& sculptedElevationMetersOut) noexcept {
    using namespace engine::terrainArchetypes;
    fluidSampleOut = ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
    sculptedElevationMetersOut = worldContext.solidSeabedElevationMeters;

    if (debugSettings.forceFallbackMode || !debugSettings.enableLocalLayer) {
        fluidSampleOut.isFallback = true;
        return;
    }

    const std::size_t moltenSlot = archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean);
    const std::size_t waterSlot = archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean);
    const float moltenWeight = regionalWeights.weights[moltenSlot];
    const float waterWeight = regionalWeights.weights[waterSlot];

    if (moltenWeight > 0.995f) {
        const LocalFeatureArchetypeResult moltenResult =
            engine::terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
                worldContext.worldPositionMeters, worldContext.elevationMeters, worldContext,
                archetypeFluidCanonicalFilterWidthMeters);
        if (!worldContext.hasWater && debugSettings.enableVolumeChannel) {
            const double depositedMeters =
                engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.liveDepositedThicknessMeters);
            sculptedElevationMetersOut =
                worldContext.elevationMeters - moltenResult.volume.signedDistanceMeters + depositedMeters;
        }
        if (debugSettings.enableFluidChannel && moltenResult.fluid.hasFluid) {
            fluidSampleOut = moltenResult.fluid;
        }
        return;
    }

    ArchetypeCachedPointSample cachedPoint{};
    if (!worldContext.hasWater && !regionalWeights.isFallback && debugSettings.enableVolumeChannel) {
        const ArchetypeLandCornerElevationSample elevationSample =
            evaluateArchetypeLandCornerElevationSample(worldContext.unitDirection, worldContext, regionalWeights, 1.0,
                                                       archetypeFluidCanonicalFilterWidthMeters, &cachedPoint);
        if (elevationSample.valid) {
            sculptedElevationMetersOut = elevationSample.solidBedElevationMeters;
        }
    }

    if (!debugSettings.enableFluidChannel) {
        return;
    }

    if (moltenWeight > 0.0f && moltenWeight >= waterWeight) {
        const LocalFeatureArchetypeResult moltenResult =
            engine::terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
                worldContext.worldPositionMeters, worldContext.elevationMeters, worldContext,
                archetypeFluidCanonicalFilterWidthMeters);
        if (moltenResult.fluid.hasFluid) {
            fluidSampleOut = moltenResult.fluid;
            return;
        }
    }

    if (waterWeight > 0.0f && worldContext.hasWater && worldContext.waterDepthMeters >= liquidWaterMinimumDepthMeters) {
        fluidSampleOut = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = worldContext.waterSurfaceReferenceElevationMeters,
            .fluidDepthMeters = std::max(0.0, worldContext.waterDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(worldContext.surfaceTemperatureKelvin),
            .fluidMeltFraction = 0.0f,
            .coolingCrustSkinFraction = 0.0f,
            .surfaceIceCoverFraction = static_cast<float>(std::clamp(worldContext.surfaceIceFraction, 0.0, 1.0)),
            .flowVelocityMetersPerSecond =
                static_cast<float>(std::max(0.0, worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb,
            .isFallback = false,
        };
        return;
    }

    if (!worldContext.hasWater && regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights)) {
        fluidSampleOut = evaluateTerrestrialArchetypeFluidFromCachedPoint(
            worldContext.worldPositionMeters, worldContext, regionalWeights, archetypeFluidCanonicalFilterWidthMeters,
            tileEdgeMeters, cachedPoint.valid ? &cachedPoint : nullptr);
    }
}

} // namespace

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
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};
    engine::terrainArchetypes::ArchetypeDebugSettings fluidOnlyDebugSettings = debugSettings;
    fluidOnlyDebugSettings.enableMicroLayer = false;
    fluidOnlyDebugSettings.enableInstanceChannel = false;

    const bool hasValidPlanetary = engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    auto& regionalCraters = engine::surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
    engine::surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
    if (hasValidPlanetary) {
        engine::surfaceExplorer::prepareChartRegionImpactCraters(
            *relief.planetaryCells, explorer, planetRadiusMeters, {originEastMeters, originSouthMeters},
            {originEastMeters + edgeMeters, originSouthMeters + edgeMeters}, regionalCraters, &triangleHint,
            &singleTriangle);
    }
    const auto* singleTrianglePointer = singleTriangle.valid ? &singleTriangle : nullptr;
    const auto* regionalCratersPointer = regionalCraters.valid ? &regionalCraters : nullptr;
    thread_local engine::terrainArchetypes::DirectColumnTriangleCache triangleCache{};
    ++triangleCache.generation;

    thread_local std::array<detail::SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile> nodes{};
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
                hasValidPlanetary
                    ? engine::terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
                          *relief.planetaryCells, unitDirection, planetRadiusMeters, triangleHint,
                          singleTrianglePointer, regionalCratersPointer, &relief, liveEvents, &triangleCache)
                    : engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
                          relief, unitDirection, planetRadiusMeters, triangleHint, liveEvents, &triangleCache);

            const engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights =
                engine::terrainArchetypes::evaluateRegionalArchetype(worldContext, fluidOnlyDebugSettings, false);

            engine::terrainArchetypes::ArchetypeFluidSample fluidSample{};
            double sculptedElevationMeters = worldContext.solidSeabedElevationMeters;
            evaluateFastArchetypeFluidNodeInputs(worldContext, regionalWeights, tileKey.edgeMeters,
                                                 fluidOnlyDebugSettings, fluidSample, sculptedElevationMeters);

            detail::SampledFluidNode& node = nodes[detail::fluidGridSlotIndex(eastIndex, southIndex)];
            detail::populateSampledFluidNode(worldContext, fluidSample, sculptedElevationMeters, explorer, eastMeters,
                                             southMeters, node, anyFluidNode, maximumMeltFraction,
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
