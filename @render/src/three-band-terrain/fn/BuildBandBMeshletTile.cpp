#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"

#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "math/fn/Smoothstep.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"
#include "three-band-terrain/fn/SynthesizeTileStratigraphicShellBlock.hpp"

#include <algorithm>
#include <array>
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
                                               const PlanetarySurfaceRelief& planetary, double planetRadiusMeters) {
    CompiledBandBMeshletTile result{.key = tileKey};
    if (!planetary.grid || !(planetRadiusMeters > 0.0) || tileKey.boundsKey.edgeMeters <= 0) {
        return result;
    }

    constexpr std::uint32_t gridSide = bandBGridPointsPerSide;
    constexpr std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const double originEastMeters = static_cast<double>(tileKey.boundsKey.westMeters);
    const double originSouthMeters = static_cast<double>(tileKey.boundsKey.northMeters);
    const double edgeMeters = static_cast<double>(tileKey.boundsKey.edgeMeters);
    const double nodeSpacingMeters = edgeMeters / static_cast<double>(gridSide - 1U);

    StratifiedReliefTileInput tileInput{
        .gridPointCountEast = gridSide,
        .gridPointCountSouth = gridSide,
        .originEastMeters = originEastMeters,
        .originSouthMeters = originSouthMeters,
        .nodeSpacingMeters = nodeSpacingMeters,
    };
    tileInput.surfaceElevationMeters.resize(nodeCount, 0.0);
    tileInput.shearDiscontinuityDisplacementMeters.resize(nodeCount, 0.0);
    tileInput.drainageAccumulationSquareMeters.resize(nodeCount, 0.0);

    std::vector<BandBSampledNodeRecord> sampledNodes(nodeCount);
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
            double continuousElevationMeters = 0.0;
            const SurfaceMaterialSample sample = samplePlanetarySurfaceWithHint(
                planetary, surfaceDirectionUnit, triangleHint, &continuousElevationMeters, nullptr, nullptr, false,
                nullptr, nodeSpacingMeters);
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

            const auto& process = planetary.processFields;
            const std::uint32_t columnIndex = sample.nearestColumnIndex;
            const float coarseThickness =
                readProcessChannel(process.cellCoarseSiliciclasticThicknessMeters, columnIndex);
            const float fineThickness = readProcessChannel(process.cellFineSiliciclasticThicknessMeters, columnIndex);
            const float carbonateThickness =
                readProcessChannel(process.cellCarbonateThicknessMeters, columnIndex) +
                readProcessChannel(process.cellBiogenicCarbonateThicknessMeters, columnIndex);
            const float totalStratifiedThickness = coarseThickness + fineThickness + carbonateThickness;
            const float inverseTotal = totalStratifiedThickness > 1.0e-3f ? (1.0f / totalStratifiedThickness) : 0.0f;
            const float overburdenCover =
                std::clamp(sample.layerStack.soilCoverFraction + sample.layerStack.vegetationCoverFraction +
                               sample.layerStack.snowBlanketFraction + sample.layerStack.glacialBlueIceFraction,
                           0.0f, 1.0f);
            const auto& mesoscale = sample.landformEvaluation.mesoscaleStratified;
            sampledNodes[slot] = BandBSampledNodeRecord{
                .elevationMeters = continuousElevationMeters,
                .linearAlbedo = sample.matteAlbedoRgb,
                .bedrockSubstrateAlbedo = sample.layerStack.mineralSubstrateAlbedoRgb,
                .opticalProperties = sample.opticalProperties,
                .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
                .bareBedrockExposure = std::max(sample.opticalProperties.exposedBedrockStrata,
                                                sample.landformEvaluation.exposedBedrockBoost),
                .overburdenCoverFraction = overburdenCover,
                .snowIceCoverFraction = sample.opticalProperties.snowIceCover,
                .bedrockCompetenceFraction = mesoscale.applied ? mesoscale.exposedHorizonCompetenceFraction
                                                               : sample.landformEvaluation.sedimentaryBedResistance,
                .brittleDamageFraction = mesoscale.applied
                                             ? mesoscale.exposedHorizonBrittleDamageFraction
                                             : readProcessChannel(planetary.cellPlasticDamages, columnIndex),
                .seepageWetnessFraction = mesoscale.applied ? mesoscale.seepageFaceWetnessWeight : 0.0f,
                .stratifiedSequenceThicknessMeters = totalStratifiedThickness,
                .coarseClasticFraction = coarseThickness * inverseTotal,
                .fineClasticFraction = fineThickness * inverseTotal,
                .carbonateFraction = carbonateThickness * inverseTotal,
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

    tileInput.stratigraphicShellBlock = detail::synthesizeTileStratigraphicShellBlock(
        originEastMeters, originSouthMeters, minimumElevationMeters, maximumElevationMeters, maximumTileSlopeMagnitude,
        sampledNodes, result.hasActiveShellBlock);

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
        compiledMeshlet.vertices.size() > 65'535U) {
        result.valid = true;
        result.eligibleForBandB = false;
        return result;
    }

    result.vertices.reserve(compiledMeshlet.vertices.size());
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
    }

    const std::size_t rawIndexCount = compiledMeshlet.triangleIndices.size();
    result.paddedIndices.reserve((rawIndexCount + 1U) & ~std::size_t{1U});
    for (const std::uint32_t sourceIndex : compiledMeshlet.triangleIndices) {
        result.paddedIndices.push_back(static_cast<std::uint16_t>(sourceIndex));
    }
    if ((result.paddedIndices.size() & 1U) != 0U) {
        result.paddedIndices.push_back(0U);
    }
    result.triangleIndexCount = static_cast<std::uint32_t>(rawIndexCount);
    result.stratigraphicShellBlock = compiledMeshlet.stratigraphicShellBlock;
    detail::expandBandBTileCurvedBounds(originEastMeters, originEastMeters + edgeMeters, originSouthMeters,
                                        originSouthMeters + edgeMeters, minimumElevationMeters - 4.0,
                                        maximumElevationMeters + 4.0, planetRadiusMeters, result.minimumCurvedMeters,
                                        result.maximumCurvedMeters);
    result.eligibleForBandB = true;
    result.valid = true;
    return result;
}

} // namespace derivean::render::world
