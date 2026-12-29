#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"

#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "math/fn/Smoothstep.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"
#include "three-band-terrain/fn/MeasureAuthoritativeBandBReliefResidual.hpp"
#include "three-band-terrain/fn/SynthesizeTileStratigraphicShellBlock.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::render::world {
namespace {

using detail::BandBSampledNodeRecord;
using namespace engine::breaklineMeshlets;
using namespace engine::surfaceExplorer;

[[nodiscard]] float readProcessChannel(const std::vector<float>& channel, std::uint32_t cellIndex) noexcept {
    return cellIndex < channel.size() ? channel[cellIndex] : 0.0f;
}

} // namespace

CompiledBandBMeshletTile buildBandBMeshletTile(const BandBMeshletTileKey& tileKey, const SurfaceExplorer& explorer,
                                               const SurfaceRelief& relief, double planetRadiusMeters) {
    CompiledBandBMeshletTile result{.key = tileKey};
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0) ||
        tileKey.boundsKey.edgeMeters <= 0) {
        return result;
    }

    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    constexpr std::uint32_t gridSide = bandBGridPointsPerSide;
    constexpr std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const double originEastMeters = static_cast<double>(tileKey.boundsKey.westMeters);
    const double originSouthMeters = static_cast<double>(tileKey.boundsKey.northMeters);
    const double edgeMeters = static_cast<double>(tileKey.boundsKey.edgeMeters);
    const double nodeSpacingMeters = edgeMeters / static_cast<double>(gridSide - 1U);

    thread_local StratifiedReliefTileInput tileInput{};
    tileInput.gridPointCountEast = gridSide;
    tileInput.gridPointCountSouth = gridSide;
    tileInput.originEastMeters = originEastMeters;
    tileInput.originSouthMeters = originSouthMeters;
    tileInput.nodeSpacingMeters = nodeSpacingMeters;
    tileInput.surfaceElevationMeters.assign(nodeCount, 0.0);
    tileInput.shearDiscontinuityDisplacementMeters.assign(nodeCount, 0.0);
    tileInput.drainageAccumulationSquareMeters.assign(nodeCount, 0.0);
    tileInput.stratigraphicShellBlock = {};

    thread_local std::vector<BandBSampledNodeRecord> sampledNodes;
    sampledNodes.assign(nodeCount, BandBSampledNodeRecord{});
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
    double maximumTileSlopeMagnitude = 0.0;
    bool hasWaterSurface = false;
    bool hasConsolidatedSeaIce = false;
    bool hasDryLandNode = false;

    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        const double southMeters = originSouthMeters + static_cast<double>(southIndex) * nodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const double eastMeters = originEastMeters + static_cast<double>(eastIndex) * nodeSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(southIndex) * gridSide + eastIndex;
            const glm::dvec3 surfaceDirectionUnit = glm::normalize(surfaceDirectionToWorld(
                explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
            const double horizontalDistanceMeters =
                std::hypot(eastMeters - explorer.chartMeters.x, southMeters - explorer.chartMeters.y);
            constexpr double bandBMesoscaleHandoffRampStartMeters = 3'584.0;
            constexpr double bandBMesoscaleHandoffRampEndMeters = 5'632.0;
            const double mesoscaleCutoffFilterWidthMeters =
                std::max(nodeSpacingMeters, engine::regionalLandscape::mesoscaleFilterWidthEndMeters);
            const double farMesoscaleAttenuationWeight = simulation::math::evaluateSmoothStep(
                bandBMesoscaleHandoffRampStartMeters, bandBMesoscaleHandoffRampEndMeters, horizontalDistanceMeters);
            const double effectiveFilterWidthMeters =
                nodeSpacingMeters +
                farMesoscaleAttenuationWeight * (mesoscaleCutoffFilterWidthMeters - nodeSpacingMeters);
            double continuousElevationMeters = 0.0;
            const SurfaceMaterialSample sample =
                sampleSurfaceReliefWithHint(relief, surfaceDirectionUnit, triangleHint, &continuousElevationMeters,
                                            nullptr, nullptr, false, nullptr, effectiveFilterWidthMeters);
            const auto& ocean = sample.oceanSurfaceDecomposition;
            if (ocean.seaIceConcentrationFraction > 0.05f || ocean.seaIceThicknessMeters > 0.01f) {
                hasConsolidatedSeaIce = true;
            }
            if (ocean.hasWater || sample.landformEvaluation.hasRegionalLakeSurface) {
                hasWaterSurface = true;
            } else {
                hasDryLandNode = true;
            }

            tileInput.surfaceElevationMeters[slot] = continuousElevationMeters;
            minimumElevationMeters = std::min(minimumElevationMeters, continuousElevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, continuousElevationMeters);
            maximumTileSlopeMagnitude =
                std::max(maximumTileSlopeMagnitude, std::max(0.0, sample.landformEvaluation.combinedSlopeMagnitude));
            tileInput.shearDiscontinuityDisplacementMeters[slot] =
                static_cast<double>(sample.landformEvaluation.regionalFaultFractureWeight) *
                    std::max(1.0, std::abs(sample.landformEvaluation.tectonicElevationDeltaMeters)) +
                static_cast<double>(sample.landformEvaluation.mesoscaleStratified.breaklineSharpnessWeight) * 4.0;
            tileInput.drainageAccumulationSquareMeters[slot] =
                sample.landformEvaluation.regionalDrainageAreaLog > 0.0f
                    ? std::pow(10.0, static_cast<double>(sample.landformEvaluation.regionalDrainageAreaLog))
                    : 0.0;

            const std::uint32_t columnIndex = sample.nearestColumnIndex;
            const float overburdenCover =
                std::clamp(sample.layerStack.soilCoverFraction + sample.layerStack.vegetationCoverFraction +
                               sample.layerStack.snowBlanketFraction + sample.layerStack.glacialBlueIceFraction,
                           0.0f, 1.0f);
            const auto& mesoscale = sample.landformEvaluation.mesoscaleStratified;
            sampledNodes[slot] = BandBSampledNodeRecord{
                .elevationMeters = continuousElevationMeters,
                .mesoscaleElevationDeltaMeters = mesoscale.applied ? mesoscale.elevationDeltaMeters : 0.0,
                .linearAlbedo = sample.matteAlbedoRgb,
                .bedrockSubstrateAlbedo = sample.layerStack.mineralSubstrateAlbedoRgb,
                .opticalProperties = sample.opticalProperties,
                .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
                .bareBedrockExposure = std::max(sample.opticalProperties.exposedBedrockStrata,
                                                sample.landformEvaluation.exposedBedrockBoost),
                .overburdenCoverFraction = overburdenCover,
                .snowIceCoverFraction = sample.opticalProperties.snowIceCover,
                .brittleDamageFraction = mesoscale.applied
                                             ? mesoscale.exposedHorizonBrittleDamageFraction
                                             : readProcessChannel(planetary.cellPlasticDamages, columnIndex),
                .seepageWetnessFraction = mesoscale.applied ? mesoscale.seepageFaceWetnessWeight : 0.0f,
                .mesoscaleApplied = mesoscale.applied,
                .authoritativeMoltenPlate = sample.hasNearbyMoltenFluid && sample.liquidMassFraction > 0.05f,
            };
        }
    }

    const bool exceedsTranslucentWaterEdge =
        tileKey.boundsKey.edgeMeters > static_cast<std::int32_t>(maximumTranslucentWaterChunkMeters);
    if (hasConsolidatedSeaIce || !hasDryLandNode || (hasWaterSurface && exceedsTranslucentWaterEdge)) {
        result.valid = true;
        result.eligibleForBandB = false;
        return result;
    }

    detail::evaluateBandBGridSlopesAndBedrockExposure(tileInput.surfaceElevationMeters, sampledNodes, gridSide,
                                                      nodeSpacingMeters, maximumTileSlopeMagnitude);

    BreaklineMeshletCompileOptions compileOptions{};
    compileOptions.boundaryStitch = MeshletBoundaryStitchSpecification{
        .westBorderStepCells = (tileKey.coarseEdgesMask & westCoarseEdge) != 0U ? 2U : 1U,
        .eastBorderStepCells = (tileKey.coarseEdgesMask & eastCoarseEdge) != 0U ? 2U : 1U,
        .northBorderStepCells = (tileKey.coarseEdgesMask & northCoarseEdge) != 0U ? 2U : 1U,
        .southBorderStepCells = (tileKey.coarseEdgesMask & southCoarseEdge) != 0U ? 2U : 1U,
    };
    compileOptions.minimumTriangleRetentionFraction = 0.20;
    compileOptions.maximumQuadricErrorSquareMeters = std::max(0.04, 0.0004 * nodeSpacingMeters * nodeSpacingMeters);

    const BreaklineAlignedMeshlet compiledMeshlet = compileBreaklineAlignedMeshlet(tileInput, compileOptions);
    if (compiledMeshlet.vertices.empty() || compiledMeshlet.triangleIndices.size() < 3U ||
        compiledMeshlet.vertices.size() > 60'000U) {
        result.valid = true;
        result.eligibleForBandB = false;
        return result;
    }

    const detail::AuthoritativeBandBReliefResidual authoritativeResidual =
        detail::measureAuthoritativeBandBReliefResidual(tileInput.surfaceElevationMeters, sampledNodes, gridSide,
                                                        originEastMeters, originSouthMeters, nodeSpacingMeters,
                                                        compiledMeshlet);
    result.stratigraphicShellBlock = detail::synthesizeTileStratigraphicShellBlock(
        explorer, planetary, planetRadiusMeters, originEastMeters + 0.5 * edgeMeters,
        originSouthMeters + 0.5 * edgeMeters, minimumElevationMeters, maximumElevationMeters, maximumTileSlopeMagnitude,
        sampledNodes, authoritativeResidual, result.hasActiveShellBlock);

    result.vertices.reserve(compiledMeshlet.vertices.size() + 64U);
    thread_local std::vector<std::uint8_t> boundaryEdgeMasks;
    boundaryEdgeMasks.clear();
    boundaryEdgeMasks.reserve(compiledMeshlet.vertices.size());
    for (const BreaklineMeshletVertex& sourceVertex : compiledMeshlet.vertices) {
        const BandBSampledNodeRecord attributes = detail::interpolateBandBNodeAttributes(
            sampledNodes, gridSide, originEastMeters, originSouthMeters, nodeSpacingMeters,
            static_cast<double>(sourceVertex.positionMeters.x), static_cast<double>(sourceVertex.positionMeters.z));
        const double slopeSine = std::sqrt(std::max(0.0, 1.0 - static_cast<double>(sourceVertex.unitNormal.y) *
                                                                   static_cast<double>(sourceVertex.unitNormal.y)));
        const float steepSlopeWeight = static_cast<float>(simulation::math::evaluateSmoothStep(0.45, 0.72, slopeSine));
        const float bedrockWeight = static_cast<float>(
            simulation::math::evaluateSmoothStep(0.25, 0.65, static_cast<double>(attributes.bareBedrockExposure)));
        const float steepShellWeight =
            result.hasActiveShellBlock
                ? std::clamp(steepSlopeWeight * bedrockWeight * (1.0f - attributes.overburdenCoverFraction), 0.0f, 1.0f)
                : 0.0f;
        const glm::vec2 encodedNormal = encodeOctahedralChartUnitNormal(sourceVertex.unitNormal);
        const float packedTemperature = packSurfaceTemperatureAndAttributesToSafeFloat(
            attributes.surfaceTemperatureKelvin, attributes.opticalProperties, attributes.authoritativeMoltenPlate);
        const float packedAlbedo =
            packSurfaceMatteAlbedoToSafeFloat(attributes.linearAlbedo, 0.0f, attributes.snowIceCoverFraction);
        result.vertices.push_back(BreaklineMeshletGpuVertex{
            .positionChartAndSteepShellWeight = {sourceVertex.positionMeters.x, sourceVertex.positionMeters.y,
                                                 sourceVertex.positionMeters.z, steepShellWeight},
            .octahedralNormalAndThermalAlbedo = {encodedNormal.x, encodedNormal.y, packedTemperature, packedAlbedo},
        });
        boundaryEdgeMasks.push_back(sourceVertex.boundaryEdgeMask);
    }

    const std::size_t rawIndexCount = compiledMeshlet.triangleIndices.size();
    result.paddedIndices.reserve(rawIndexCount + 384U);
    for (const std::uint32_t sourceIndex : compiledMeshlet.triangleIndices) {
        result.paddedIndices.push_back(static_cast<std::uint16_t>(sourceIndex));
    }
    result.triangleIndexCount = static_cast<std::uint32_t>(rawIndexCount);
    detail::appendBandBPerimeterSkirts(result.vertices, result.paddedIndices, result.triangleIndexCount,
                                       boundaryEdgeMasks, edgeMeters);
    detail::expandBandBTileCurvedBounds(originEastMeters, originEastMeters + edgeMeters, originSouthMeters,
                                        originSouthMeters + edgeMeters, minimumElevationMeters - 4.0,
                                        maximumElevationMeters + 4.0, planetRadiusMeters, result.minimumCurvedMeters,
                                        result.maximumCurvedMeters);
    result.eligibleForBandB = true;
    result.valid = true;
    return result;
}

} // namespace derivean::render::world
