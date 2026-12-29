#include "terrain-tile-manager/fn/CompileCdlodHeightfieldTile.hpp"

#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/BuildCdlodCompanionFluidTile.hpp"
#include "terrain-tile-manager/fn/PackCdlodHeightfieldVertex.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::render::terrainTileManager {
namespace {

using namespace engine::terrainArchetypes;

constexpr std::uint32_t haloGridSide = cdlodTileGridPointsPerSide + 2U;
constexpr std::size_t haloGridNodeCount = static_cast<std::size_t>(haloGridSide) * haloGridSide;
constexpr std::size_t coarseHaloNodeCount =
    static_cast<std::size_t>(detail::cdlodCoarseHaloSide) * detail::cdlodCoarseHaloSide;

[[nodiscard]] double evaluateFastNodeElevationMeters(const WorldArchetypeContext& context,
                                                     const RegionalArchetypeWeights& weights, double filterWidthMeters,
                                                     bool& isSculptedLandOut) noexcept {
    const ArchetypeIdentifier primary = weights.primaryIdentifier;
    isSculptedLandOut = !weights.isFallback && detail::isCdlodSculptedLandArchetype(primary);
    if (weights.isFallback || primary == ArchetypeIdentifier::Fallback) {
        return context.solidSeabedElevationMeters;
    }
    if (primary == ArchetypeIdentifier::LiquidWaterOcean) {
        return context.hasWater ? engine::surfaceVolumetricTerrain::clampVolumetricSubmergedBedElevationMeters(
                                      context.solidSeabedElevationMeters, context.waterSurfaceReferenceElevationMeters)
                                : context.solidSeabedElevationMeters;
    }
    if (primary == ArchetypeIdentifier::MoltenSilicateOcean &&
        filterWidthMeters >= moltenCrustReliefFilterFadeEndMeters) {
        return context.solidSeabedElevationMeters;
    }
    const ArchetypeLandCornerElevationSample sample =
        evaluateArchetypeLandCornerElevationSample(context.unitDirection, context, weights, 1.0, filterWidthMeters);
    return sample.valid ? sample.solidBedElevationMeters : context.solidSeabedElevationMeters;
}

[[nodiscard]] glm::vec3 computeCentralDifferenceNormal(double westElevation, double eastElevation,
                                                       double northElevation, double southElevation,
                                                       double doubleSpacingMeters) noexcept {
    const double gradientEast = (eastElevation - westElevation) / doubleSpacingMeters;
    const double gradientSouth = (southElevation - northElevation) / doubleSpacingMeters;
    return glm::normalize(glm::vec3{static_cast<float>(-gradientEast), 1.0f, static_cast<float>(-gradientSouth)});
}

} // namespace

void compileCdlodHeightfieldTile(const TerrainTileBoundsKey& boundsKey, const ArchetypeLodContext& lodContext,
                                 const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                 const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                 CompiledTerrainTile& compiledOut) {
    const double originEastMeters = static_cast<double>(boundsKey.westMeters);
    const double originSouthMeters = static_cast<double>(boundsKey.northMeters);
    const double edgeMeters = static_cast<double>(boundsKey.edgeMeters);
    const double vertexSpacingMeters = edgeMeters / static_cast<double>(cdlodTileCellsPerSide);
    const double coarseSpacingMeters = 2.0 * vertexSpacingMeters;
    constexpr ArchetypeDebugSettings solidDebugSettings{.enableMicroLayer = false, .enableInstanceChannel = false};
    const LiveArchetypeEvents liveEvents{};

    thread_local std::vector<WorldArchetypeContext> interiorContexts;
    thread_local std::vector<RegionalArchetypeWeights> interiorWeights;
    thread_local std::vector<double> haloFineElevations;
    thread_local std::vector<double> coarseHaloElevations;
    thread_local std::vector<glm::vec3> coarseEvenNormals;
    interiorContexts.resize(cdlodTileVertexCount);
    interiorWeights.resize(cdlodTileVertexCount);
    haloFineElevations.assign(haloGridNodeCount, 0.0);
    coarseHaloElevations.assign(coarseHaloNodeCount, 0.0);
    coarseEvenNormals.assign(static_cast<std::size_t>(detail::cdlodCoarseEvenSide) * detail::cdlodCoarseEvenSide,
                             glm::vec3{0.0f, 1.0f, 0.0f});

    std::uint32_t triangleHint = 0U;
    const auto sampleDirectionAt = [&](double eastMeters, double southMeters) noexcept -> core::Vector3Double {
        const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
        return {direction.x, direction.y, direction.z};
    };

    const bool coarseFilterDiffers = vertexSpacingMeters >= 0.5;
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
    for (std::uint32_t haloSouth = 0U; haloSouth < haloGridSide; ++haloSouth) {
        const double southMeters =
            originSouthMeters + static_cast<double>(static_cast<int>(haloSouth) - 1) * vertexSpacingMeters;
        for (std::uint32_t haloEast = 0U; haloEast < haloGridSide; ++haloEast) {
            const double eastMeters =
                originEastMeters + static_cast<double>(static_cast<int>(haloEast) - 1) * vertexSpacingMeters;
            const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
                relief, sampleDirectionAt(eastMeters, southMeters), planetRadiusMeters, triangleHint, liveEvents);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, solidDebugSettings);
            bool isSculptedLand = false;
            const double fineElevation =
                evaluateFastNodeElevationMeters(context, weights, vertexSpacingMeters, isSculptedLand);
            haloFineElevations[static_cast<std::size_t>(haloSouth) * haloGridSide + haloEast] = fineElevation;
            if (haloSouth < 1U || haloSouth > cdlodTileGridPointsPerSide || haloEast < 1U ||
                haloEast > cdlodTileGridPointsPerSide) {
                continue;
            }
            const std::uint32_t eastIndex = haloEast - 1U;
            const std::uint32_t southIndex = haloSouth - 1U;
            const std::size_t slot = static_cast<std::size_t>(southIndex) * cdlodTileGridPointsPerSide + eastIndex;
            interiorContexts[slot] = context;
            interiorWeights[slot] = weights;
            minimumElevationMeters = std::min(minimumElevationMeters, fineElevation);
            maximumElevationMeters = std::max(maximumElevationMeters, fineElevation);
            if ((eastIndex & 1U) == 0U && (southIndex & 1U) == 0U) {
                double coarseElevation = fineElevation;
                if (coarseFilterDiffers &&
                    (isSculptedLand || vertexSpacingMeters < moltenCrustReliefFilterFadeEndMeters)) {
                    bool unusedLand = false;
                    coarseElevation =
                        evaluateFastNodeElevationMeters(context, weights, coarseSpacingMeters, unusedLand);
                }
                coarseHaloElevations[static_cast<std::size_t>((southIndex / 2U) + 1U) * detail::cdlodCoarseHaloSide +
                                     ((eastIndex / 2U) + 1U)] = coarseElevation;
                minimumElevationMeters = std::min(minimumElevationMeters, coarseElevation);
                maximumElevationMeters = std::max(maximumElevationMeters, coarseElevation);
            }
        }
    }

    for (std::uint32_t coarseSouth = 0U; coarseSouth < detail::cdlodCoarseHaloSide; ++coarseSouth) {
        for (std::uint32_t coarseEast = 0U; coarseEast < detail::cdlodCoarseHaloSide; ++coarseEast) {
            if (coarseSouth >= 1U && coarseSouth <= detail::cdlodCoarseEvenSide && coarseEast >= 1U &&
                coarseEast <= detail::cdlodCoarseEvenSide) {
                continue;
            }
            const double eastMeters =
                originEastMeters + static_cast<double>(static_cast<int>(coarseEast) - 1) * coarseSpacingMeters;
            const double southMeters =
                originSouthMeters + static_cast<double>(static_cast<int>(coarseSouth) - 1) * coarseSpacingMeters;
            const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
                relief, sampleDirectionAt(eastMeters, southMeters), planetRadiusMeters, triangleHint, liveEvents);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, solidDebugSettings);
            bool unusedLand = false;
            coarseHaloElevations[static_cast<std::size_t>(coarseSouth) * detail::cdlodCoarseHaloSide + coarseEast] =
                evaluateFastNodeElevationMeters(context, weights, coarseSpacingMeters, unusedLand);
        }
    }

    for (std::uint32_t southEven = 0U; southEven < detail::cdlodCoarseEvenSide; ++southEven) {
        for (std::uint32_t eastEven = 0U; eastEven < detail::cdlodCoarseEvenSide; ++eastEven) {
            const std::size_t center =
                static_cast<std::size_t>(southEven + 1U) * detail::cdlodCoarseHaloSide + (eastEven + 1U);
            coarseEvenNormals[static_cast<std::size_t>(southEven) * detail::cdlodCoarseEvenSide + eastEven] =
                computeCentralDifferenceNormal(coarseHaloElevations[center - 1U], coarseHaloElevations[center + 1U],
                                               coarseHaloElevations[center - detail::cdlodCoarseHaloSide],
                                               coarseHaloElevations[center + detail::cdlodCoarseHaloSide],
                                               2.0 * coarseSpacingMeters);
        }
    }

    thread_local std::array<archetypeFluid::detail::SampledFluidNode,
                            archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>
        fluidNodes{};
    bool anyFluidNode = false;
    float minimumFluidIceCover = 1.0f;
    compiledOut.cdlodSolidVertices.resize(cdlodTileVertexCount);
    for (std::uint32_t southIndex = 0U; southIndex < cdlodTileGridPointsPerSide; ++southIndex) {
        const double southMeters = originSouthMeters + static_cast<double>(southIndex) * vertexSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < cdlodTileGridPointsPerSide; ++eastIndex) {
            const double eastMeters = originEastMeters + static_cast<double>(eastIndex) * vertexSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(southIndex) * cdlodTileGridPointsPerSide + eastIndex;
            const std::size_t haloCenter = static_cast<std::size_t>(southIndex + 1U) * haloGridSide + (eastIndex + 1U);
            const double fineElevation = haloFineElevations[haloCenter];
            const glm::vec3 fineNormal = computeCentralDifferenceNormal(
                haloFineElevations[haloCenter - 1U], haloFineElevations[haloCenter + 1U],
                haloFineElevations[haloCenter - haloGridSide], haloFineElevations[haloCenter + haloGridSide],
                2.0 * vertexSpacingMeters);
            double coarseElevation = fineElevation;
            glm::vec3 coarseNormal = fineNormal;
            detail::interpolateCdlodCoarseMorphTarget(eastIndex, southIndex, coarseHaloElevations, coarseEvenNormals,
                                                      coarseElevation, coarseNormal);
            compiledOut.cdlodSolidVertices[slot] = detail::packCdlodHeightfieldVertex(
                eastMeters, southMeters, fineElevation, coarseElevation, fineNormal, coarseNormal,
                interiorContexts[slot], interiorWeights[slot], lodContext, planetRadiusMeters, vertexSpacingMeters);
            if ((eastIndex & 1U) == 0U && (southIndex & 1U) == 0U) {
                detail::populateCdlodCompanionFluidNode(interiorContexts[slot], interiorWeights[slot], fineElevation,
                                                        boundsKey.edgeMeters, explorer, eastMeters, southMeters,
                                                        eastIndex / 2U, southIndex / 2U, fluidNodes, anyFluidNode,
                                                        minimumFluidIceCover);
            }
        }
    }

    compiledOut.hasSolidGeometry = true;
    compiledOut.representationKind = TerrainTileRepresentationKind::CdlodHeightfield;
    if (std::isfinite(minimumElevationMeters) && std::isfinite(maximumElevationMeters)) {
        world::detail::expandBandBTileCurvedBounds(originEastMeters, originEastMeters + edgeMeters, originSouthMeters,
                                                   originSouthMeters + edgeMeters, minimumElevationMeters - 2.0,
                                                   maximumElevationMeters + 2.0, planetRadiusMeters,
                                                   compiledOut.minimumCurvedMeters, compiledOut.maximumCurvedMeters);
        compiledOut.hasCurvedBounds = true;
    }
    if (anyFluidNode) {
        detail::finalizeCdlodCompanionFluidTile(boundsKey, planetRadiusMeters, fluidNodes, 0.0f, minimumFluidIceCover,
                                                compiledOut.fluidTile, compiledOut.minimumCurvedMeters,
                                                compiledOut.maximumCurvedMeters, compiledOut.hasCurvedBounds);
        compiledOut.hasFluidGeometry = compiledOut.fluidTile.hasFluid && !compiledOut.fluidTile.vertices.empty();
    }
    archetypeInstances::compileCdlodTileArchetypeInstances(
        boundsKey.westMeters, boundsKey.northMeters, boundsKey.edgeMeters,
        computeCdlodLodLevelForEdgeMeters(boundsKey.edgeMeters), cdlodTileCellsPerSide, explorer, planetRadiusMeters,
        interiorContexts, haloFineElevations, haloGridSide, vertexSpacingMeters, compiledOut.archetypeInstances);
    compiledOut.hasArchetypeInstances = !compiledOut.archetypeInstances.empty();
}

} // namespace derivean::render::terrainTileManager
