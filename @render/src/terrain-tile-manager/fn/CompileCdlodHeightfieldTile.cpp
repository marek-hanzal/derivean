// Cohesive Band B/C CDLOD heightfield tile compiler (253 lines): evaluates fine/coarse halo grids, SIMD morph
// normals, packed terrain vertices, companion fluid nodes, and tile archetype instances in one pass.
#include "terrain-tile-manager/fn/CompileCdlodHeightfieldTile.hpp"

#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/BuildCdlodCompanionFluidTile.hpp"
#include "terrain-tile-manager/fn/InternalCdlodElevationHelpers.hpp"
#include "terrain-tile-manager/fn/PackCdlodHeightfieldVertex.hpp"
#include "terrain-tile-manager/fn/SimdCdlodNormals.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
    thread_local std::vector<ArchetypeCachedPointSample> interiorCachedPoints;
    thread_local std::vector<double> haloFineElevations, coarseHaloElevations, coarseElevations;
    thread_local std::vector<glm::vec3> coarseEvenNormals, fineNormals;
    thread_local std::vector<glm::vec4> encodedOctahedralPairs;
    thread_local PreparedBolideTileCraterList preparedBolideCraters;
    interiorContexts.resize(cdlodTileVertexCount);
    interiorWeights.resize(cdlodTileVertexCount);
    interiorCachedPoints.resize(cdlodTileVertexCount);
    haloFineElevations.assign(haloGridNodeCount, 0.0);
    coarseHaloElevations.assign(coarseHaloNodeCount, 0.0);
    coarseEvenNormals.assign(static_cast<std::size_t>(detail::cdlodCoarseEvenSide) * detail::cdlodCoarseEvenSide,
                             glm::vec3{0.0f, 1.0f, 0.0f});
    preparedBolideCraters.valid = false;
    bool preparedBolideAttempted = false;

    const bool hasValidPlanetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    auto& regionalCraters = engine::surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
    engine::surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
    if (hasValidPlanetary) {
        engine::surfaceExplorer::prepareChartRegionImpactCraters(
            *relief.planetaryCells, explorer, planetRadiusMeters,
            {originEastMeters - coarseSpacingMeters, originSouthMeters - coarseSpacingMeters},
            {originEastMeters + edgeMeters + coarseSpacingMeters, originSouthMeters + edgeMeters + coarseSpacingMeters},
            regionalCraters, &triangleHint, &singleTriangle);
    }
    const auto* singleTrianglePointer = singleTriangle.valid ? &singleTriangle : nullptr;
    const auto* regionalCratersPointer = regionalCraters.valid ? &regionalCraters : nullptr;
    thread_local DirectColumnTriangleCache triangleCache{};
    ++triangleCache.generation;

    const auto sampleDirectContext = [&](double eastMeters, double southMeters) noexcept -> WorldArchetypeContext {
        const core::Vector3Double unitDirection =
            detail::sampleCdlodChartUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
        if (hasValidPlanetary) {
            return sampleWorldArchetypeContextFromPlanetaryReliefDirect(
                *relief.planetaryCells, unitDirection, planetRadiusMeters, triangleHint, singleTrianglePointer,
                regionalCratersPointer, &relief, liveEvents, &triangleCache);
        }
        return sampleWorldArchetypeContextDirect(relief, unitDirection, planetRadiusMeters, triangleHint, liveEvents,
                                                 &triangleCache);
    };
    const auto ensureBolidePrepared = [&](const WorldArchetypeContext& context,
                                          const RegionalArchetypeWeights& weights) noexcept {
        if (!preparedBolideAttempted &&
            weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)] > 0.0f) {
            preparedBolideAttempted = true;
            detail::prepareCdlodTileBolideCraterList(explorer, planetRadiusMeters, originEastMeters, originSouthMeters,
                                                     edgeMeters, coarseSpacingMeters, vertexSpacingMeters,
                                                     context.planetSeed, preparedBolideCraters);
        }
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
            const WorldArchetypeContext context = sampleDirectContext(eastMeters, southMeters);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, solidDebugSettings, false);
            ensureBolidePrepared(context, weights);

            const bool isInterior = haloSouth >= 1U && haloSouth <= cdlodTileGridPointsPerSide && haloEast >= 1U &&
                                    haloEast <= cdlodTileGridPointsPerSide;
            const std::size_t interiorSlot =
                isInterior ? (static_cast<std::size_t>(haloSouth - 1U) * cdlodTileGridPointsPerSide + (haloEast - 1U))
                           : 0U;
            const PreparedBolideTileCraterList* activeBolideCraters =
                preparedBolideCraters.valid ? &preparedBolideCraters : nullptr;
            bool isSculptedLand = false;
            const double fineElevation = detail::evaluateFastCdlodNodeElevationMeters(
                context, weights, vertexSpacingMeters, isSculptedLand,
                isInterior ? &interiorCachedPoints[interiorSlot] : nullptr, activeBolideCraters, stratigraphyState);
            haloFineElevations[static_cast<std::size_t>(haloSouth) * haloGridSide + haloEast] = fineElevation;
            if (!isInterior) {
                continue;
            }
            const std::uint32_t eastIndex = haloEast - 1U;
            const std::uint32_t southIndex = haloSouth - 1U;
            interiorContexts[interiorSlot] = context;
            interiorWeights[interiorSlot] = weights;
            minimumElevationMeters = std::min(minimumElevationMeters, fineElevation);
            maximumElevationMeters = std::max(maximumElevationMeters, fineElevation);
            if ((eastIndex & 1U) == 0U && (southIndex & 1U) == 0U) {
                double coarseElevation = fineElevation;
                const float primaryWeight = weights.weights[archetypeIdentifierIndex(weights.primaryIdentifier)];
                const bool geologicalStackFilterInvariant =
                    !interiorCachedPoints[interiorSlot].hasGeologicalFieldSample ||
                    vertexSpacingMeters >= archetypeThreeDimensionalCutoffFilterMeters;
                const bool pureLandInvariant =
                    isSculptedLand && primaryWeight > 0.995f && geologicalStackFilterInvariant &&
                    coarseSpacingMeters <= archetypeMinimumNyquistFadeStartMeters(weights.primaryIdentifier);
                if (coarseFilterDiffers && !pureLandInvariant &&
                    (isSculptedLand || (weights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
                                        vertexSpacingMeters < moltenCrustReliefFilterFadeEndMeters))) {
                    bool unusedLand = false;
                    coarseElevation =
                        detail::evaluateFastCdlodNodeElevationMeters(context, weights, coarseSpacingMeters, unusedLand,
                                                                     nullptr, activeBolideCraters, stratigraphyState);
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
            const WorldArchetypeContext context = sampleDirectContext(eastMeters, southMeters);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, solidDebugSettings, false);
            ensureBolidePrepared(context, weights);
            bool unusedLand = false;
            coarseHaloElevations[static_cast<std::size_t>(coarseSouth) * detail::cdlodCoarseHaloSide + coarseEast] =
                detail::evaluateFastCdlodNodeElevationMeters(
                    context, weights, coarseSpacingMeters, unusedLand, nullptr,
                    preparedBolideCraters.valid ? &preparedBolideCraters : nullptr, stratigraphyState);
        }
    }

    detail::computeCdlodCoarseEvenNormalsSimd(coarseHaloElevations, coarseSpacingMeters, coarseEvenNormals);
    detail::computeCdlodFineAndCoarseMorphBatchSimd(haloFineElevations, haloGridSide, coarseHaloElevations,
                                                    coarseEvenNormals, vertexSpacingMeters, fineNormals,
                                                    coarseElevations, encodedOctahedralPairs);

    thread_local std::array<archetypeFluid::detail::SampledFluidNode,
                            archetypeFluid::archetypeFluidSurfaceVertexCountPerTile>
        fluidNodes{};
    bool anyFluidNode = false;
    float maximumFluidMeltFraction = 0.0f, minimumFluidIceCover = 1.0f;
    const auto* activePackBolideList = preparedBolideCraters.valid ? &preparedBolideCraters : nullptr;
    compiledOut.cdlodSolidVertices.resize(cdlodTileVertexCount);
    for (std::uint32_t southIndex = 0U; southIndex < cdlodTileGridPointsPerSide; ++southIndex) {
        const double southMeters = originSouthMeters + static_cast<double>(southIndex) * vertexSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < cdlodTileGridPointsPerSide; ++eastIndex) {
            const double eastMeters = originEastMeters + static_cast<double>(eastIndex) * vertexSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(southIndex) * cdlodTileGridPointsPerSide + eastIndex;
            const double fineElevation =
                haloFineElevations[static_cast<std::size_t>(southIndex + 1U) * haloGridSide + (eastIndex + 1U)];
            compiledOut.cdlodSolidVertices[slot] = detail::packCdlodHeightfieldVertex(
                eastMeters, southMeters, fineElevation, coarseElevations[slot], fineNormals[slot],
                glm::vec3{0.0f, 1.0f, 0.0f}, interiorContexts[slot], interiorWeights[slot], lodContext,
                planetRadiusMeters, vertexSpacingMeters, &interiorCachedPoints[slot], activePackBolideList,
                stratigraphyState, &encodedOctahedralPairs[slot]);
            if ((eastIndex & 1U) == 0U && (southIndex & 1U) == 0U) {
                detail::populateCdlodCompanionFluidNode(
                    interiorContexts[slot], interiorWeights[slot], fineElevation, boundsKey.edgeMeters, explorer,
                    eastMeters, southMeters, eastIndex / 2U, southIndex / 2U, fluidNodes, anyFluidNode,
                    maximumFluidMeltFraction, minimumFluidIceCover, &interiorCachedPoints[slot]);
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
        detail::finalizeCdlodCompanionFluidTile(boundsKey, planetRadiusMeters, fluidNodes, maximumFluidMeltFraction,
                                                minimumFluidIceCover, compiledOut.fluidTile,
                                                compiledOut.minimumCurvedMeters, compiledOut.maximumCurvedMeters,
                                                compiledOut.hasCurvedBounds, compiledOut.cdlodSolidVertices);
        compiledOut.hasFluidGeometry = compiledOut.fluidTile.hasFluid && !compiledOut.fluidTile.vertices.empty();
    }
    archetypeInstances::compileCdlodTileArchetypeInstances(
        boundsKey.westMeters, boundsKey.northMeters, boundsKey.edgeMeters,
        computeCdlodLodLevelForEdgeMeters(boundsKey.edgeMeters), cdlodTileCellsPerSide, explorer, relief,
        planetRadiusMeters, interiorContexts, haloFineElevations, haloGridSide, vertexSpacingMeters,
        compiledOut.archetypeInstances);
    compiledOut.hasArchetypeInstances = !compiledOut.archetypeInstances.empty();
}

} // namespace derivean::render::terrainTileManager
