#include "surface-rock-formations/fn/BuildRockFormationTileMesh.hpp"

#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/fn/InternalRockFormationCleavagePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationGeologicalStructure.hpp"
#include "surface-rock-formations/fn/InternalRockFormationHermiteGrid.hpp"
#include "surface-rock-formations/fn/InternalRockFormationTileGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::engine::surfaceRockFormations {
namespace {

using simulation::math::evaluateSmoothStep;

[[nodiscard]] float evaluateRockFormationVertexOcclusion(const PreparedRockFormationColumn& vertexColumn,
                                                         const detail::RockFormationBasalGeometrySample& geometry,
                                                         double vertexElevation, glm::vec3 unitNormal,
                                                         double ceilingCutoffElevation) noexcept {
    const auto probeClearance = [&](glm::dvec3 rawDirection, double distanceMeters) noexcept -> double {
        const double directionLength = glm::length(rawDirection);
        const glm::dvec3 offsetMeters =
            directionLength > 1.0e-6 ? (rawDirection / directionLength) * distanceMeters : glm::dvec3{0.0};
        if (!(directionLength > 1.0e-6) || vertexElevation + offsetMeters.y >= ceilingCutoffElevation) {
            return 1.0;
        }
        const double floorOffset = offsetMeters.x * geometry.floorSlopeEast + offsetMeters.z * geometry.floorSlopeSouth;
        const double signedDistance = evaluatePreparedRockFormationColumnOffsetDistanceMeters(
            vertexColumn, offsetMeters, floorOffset, vertexElevation);
        return std::clamp(signedDistance / distanceMeters, 0.0, 1.0);
    };

    const glm::dvec3 skyDirection = glm::dvec3{0.0, 0.75, 0.0} + 0.25 * glm::dvec3(unitNormal);
    double accumulatedOcclusion = 0.0;
    for (std::size_t tapIndex = 0U; tapIndex < rockFormationOcclusionTapDistancesMeters.size(); ++tapIndex) {
        accumulatedOcclusion +=
            rockFormationOcclusionTapWeights[tapIndex] *
            (1.0 - probeClearance(skyDirection, rockFormationOcclusionTapDistancesMeters[tapIndex]));
    }
    const double creviceOcclusion =
        0.55 * (1.0 - probeClearance(glm::dvec3{0.0, 0.35, 0.0} + 0.65 * glm::dvec3(unitNormal),
                                     rockFormationCreviceTapDistanceMeters));
    const double upwardComponent = static_cast<double>(unitNormal.y);
    const double basalProximity = 1.0 - evaluateSmoothStep(-0.15, rockFormationBasalContactHeightMeters,
                                                           vertexElevation - geometry.floorElevationMeters);
    const double basalOcclusion = rockFormationBasalContactMaximumOcclusion * basalProximity *
                                  (1.0 - 0.35 * std::clamp(upwardComponent, 0.0, 1.0));
    const double overhangOcclusion =
        std::max({accumulatedOcclusion, std::clamp(-upwardComponent, 0.0, 1.0) * 0.45, creviceOcclusion});
    return static_cast<float>(std::clamp(1.0 - (1.0 - overhangOcclusion) * (1.0 - basalOcclusion), 0.0, 1.0));
}

} // namespace

RockFormationTileMesh buildRockFormationTileMesh(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const RockFormationTileKey& tileKey,
    const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters) {
    RockFormationTileMesh result{};
    result.tileOriginChartMeters = {static_cast<double>(tileKey.tileIndexX) * rockFormationTileSizeMeters,
                                    static_cast<double>(tileKey.tileIndexZ) * rockFormationTileSizeMeters};
    if (!surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary) || !planetary.processFields.valid ||
        !(radiusMeters > 0.0)) {
        return result;
    }

    const std::uint32_t detailTier = std::min(tileKey.levelOfDetail, 2U);
    const double cellSpacingMeters =
        rockFormationLevelOfDetailZeroCellSpacingMeters * static_cast<double>(1U << detailTier);
    const std::uint32_t cellCountHorizontal = (rockFormationLevelOfDetailZeroInteriorCellsPerSide >> detailTier) +
                                              2U * rockFormationHorizontalGhostCellMargin;
    const double ghostMarginMeters = static_cast<double>(rockFormationHorizontalGhostCellMargin) * cellSpacingMeters;
    const auto* activeSingleTriangle =
        (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid) ? sharedSingleTriangle : nullptr;
    const auto* activeRegionalCraters =
        (sharedRegionalCraters != nullptr && sharedRegionalCraters->valid) ? sharedRegionalCraters : nullptr;
    surfaceExplorer::SingleDelaunayTriangleRegion localSingleTriangle{};
    simulation::crustalImpacts::RegionalImpactCraterSet localRegionalCraters{};
    if (activeSingleTriangle == nullptr || activeRegionalCraters == nullptr) {
        const glm::dvec2 padding{std::max(ghostMarginMeters, detail::rockFormationBasalGridSpacingMeters)};
        surfaceExplorer::prepareChartRegionImpactCraters(
            planetary, explorer, radiusMeters, result.tileOriginChartMeters - padding,
            result.tileOriginChartMeters + glm::dvec2{rockFormationTileSizeMeters} + padding, localRegionalCraters,
            nullptr, activeSingleTriangle == nullptr ? &localSingleTriangle : nullptr);
        activeSingleTriangle = (activeSingleTriangle == nullptr && localSingleTriangle.valid) ? &localSingleTriangle
                                                                                              : activeSingleTriangle;
        activeRegionalCraters = (activeRegionalCraters == nullptr && localRegionalCraters.valid)
                                    ? &localRegionalCraters
                                    : activeRegionalCraters;
    }
    const detail::RockFormationBasalColumnGrid basalGrid = detail::sampleRockFormationBasalColumnGrid(
        explorer, planetary, radiusMeters, result.tileOriginChartMeters, cellSpacingMeters, activeSingleTriangle,
        activeRegionalCraters, ghostMarginMeters);
    if (!basalGrid.hasAnyActiveFormation || !std::isfinite(basalGrid.minimumFloorElevationMeters) ||
        !std::isfinite(basalGrid.maximumFloorElevationMeters)) {
        return result;
    }

    // Snap vertical origin to an exact multiple of cellSpacingMeters so adjacent tiles share identical 3D grid planes.
    const double maximumFormationElevation =
        basalGrid.maximumFloorElevationMeters + basalGrid.maximumFormationHeightMeters;
    const double minimumVerticalElevation =
        basalGrid.minimumFloorElevationMeters - rockFormationBaseBurialMeters - rockFormationVerticalGridMarginMeters;
    const double originElevationMeters = std::floor(minimumVerticalElevation / cellSpacingMeters) * cellSpacingMeters;
    const double topElevationMeters =
        std::ceil((maximumFormationElevation + rockFormationVerticalGridMarginMeters) / cellSpacingMeters) *
        cellSpacingMeters;
    const auto cellCountVertical = static_cast<std::uint32_t>(
        std::clamp(std::llround((topElevationMeters - originElevationMeters) / cellSpacingMeters), 2LL,
                   static_cast<long long>(rockFormationMaximumVerticalCells)));
    const dualContouring::DualContouringGridSpecification specification{
        .originMeters = {result.tileOriginChartMeters.x - ghostMarginMeters, originElevationMeters,
                         result.tileOriginChartMeters.y - ghostMarginMeters},
        .cellSpacingMeters = cellSpacingMeters,
        .cellCountX = cellCountHorizontal,
        .cellCountY = cellCountVertical,
        .cellCountZ = cellCountHorizontal,
        .horizontalInteriorCellMargin = rockFormationHorizontalGhostCellMargin,
        .relativeSingularValueThreshold = dualContouring::defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = rockFormationCreaseSplitAngleDegrees,
        .clampVerticesToCells = true,
    };
    dualContouring::DualContouringMesh extracted = dualContouring::extractDualContouringMesh(
        detail::sampleRockFormationHermiteGrid(specification, basalGrid, planetary.planetSeed));
    if (extracted.vertices.empty() || extracted.triangleIndices.size() < 3U) {
        return result;
    }
    const std::size_t vertexCount = extracted.vertices.size();
    result.chartPositionsMeters.reserve(vertexCount);
    result.unitNormalsChart.reserve(vertexCount);
    result.matteAlbedoRgb.reserve(vertexCount);
    result.roofOcclusion.reserve(vertexCount);
    result.surfaceTemperatureKelvin.reserve(vertexCount);
    result.opticalProperties.reserve(vertexCount);
    result.triangleIndices = std::move(extracted.triangleIndices);
    const auto& centerProcess = basalGrid.centerProcessSample;
    double precipitationSupply = 0.0;
    double equilibriumSnow = 0.0;
    if (planetary.processFields.hasSurfaceHydrosphere && centerProcess.grossPrecipitationMetersPerSecond > 1.0e-12f) {
        precipitationSupply = evaluateSmoothStep(surfaceExplorer::snowPrecipitationSupplyLowerMetersPerSecond,
                                                 surfaceExplorer::snowPrecipitationSupplyUpperMetersPerSecond,
                                                 static_cast<double>(centerProcess.grossPrecipitationMetersPerSecond));
        equilibriumSnow = std::clamp(static_cast<double>(std::max(centerProcess.equilibriumSnowIceFraction,
                                                                  centerProcess.equilibriumGlacierFraction)),
                                     0.0, 1.0);
    }
    std::vector<bool> vertexStrictlyBuried;
    vertexStrictlyBuried.reserve(vertexCount);
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    double maximumOverhangHeight = 0.0;
    bool hasCachedPosition = false;
    glm::vec3 cachedPosition{};
    PreparedRockFormationColumn cachedColumn{};
    detail::RockFormationBasalGeometrySample cachedGeometry{};
    detail::RockFormationBasalOpticsSample cachedOptics{};
    for (const dualContouring::DualContouringVertex& vertex : extracted.vertices) {
        const glm::dvec3 chartPosition{vertex.positionMeters.x, vertex.positionMeters.y, vertex.positionMeters.z};
        if (!hasCachedPosition || vertex.positionMeters != cachedPosition) {
            cachedPosition = vertex.positionMeters;
            const glm::dvec2 horizontalPosition{chartPosition.x, chartPosition.z};
            cachedGeometry = detail::interpolateRockFormationBasalGeometry(basalGrid, horizontalPosition);
            cachedOptics = detail::interpolateRockFormationBasalOptics(basalGrid, horizontalPosition);
            cachedColumn = prepareRockFormationColumn(horizontalPosition, cachedGeometry.floorElevationMeters,
                                                      cachedGeometry.provinceWeights, cachedGeometry.strikeAxisChart,
                                                      planetary.planetSeed);
            hasCachedPosition = true;
        }
        vertexStrictlyBuried.push_back(
            detail::isRockFormationVertexStrictlyBuried(cachedGeometry, chartPosition.y, vertex.unitNormal.y));
        const float strataBand = static_cast<float>(
            1.0 + 0.08 * detail::evaluateSteppedStrataOffsetMeters(chartPosition.y, 2.35, 0.0, 1.0,
                                                                   planetary.planetSeed ^ 0x517CC1B727220A95ULL));
        const float vertexRoofOcclusion = evaluateRockFormationVertexOcclusion(
            cachedColumn, cachedGeometry, chartPosition.y, vertex.unitNormal, maximumFormationElevation + 0.5);
        result.chartPositionsMeters.push_back(chartPosition);
        result.unitNormalsChart.push_back(vertex.unitNormal);
        result.matteAlbedoRgb.push_back(
            glm::clamp(cachedOptics.rockAlbedoRgb * strataBand, glm::vec3{0.02f}, glm::vec3{0.94f}));
        result.roofOcclusion.push_back(vertexRoofOcclusion);
        result.surfaceTemperatureKelvin.push_back(cachedOptics.surfaceTemperatureKelvin);
        result.opticalProperties.push_back(detail::evaluateRockFormationVertexOptics(
            precipitationSupply, equilibriumSnow, cachedGeometry, cachedOptics, chartPosition.y, vertex.unitNormal.y,
            vertexRoofOcclusion));
        minimumElevation = std::min(minimumElevation, chartPosition.y);
        maximumElevation = std::max(maximumElevation, chartPosition.y);
        if (vertex.unitNormal.y < -0.35f) {
            maximumOverhangHeight =
                std::max(maximumOverhangHeight, chartPosition.y - cachedOptics.floorElevationMeters);
        }
    }
    detail::pruneStrictlyUndergroundRockFormationTriangles(result.triangleIndices, vertexStrictlyBuried);
    if (result.triangleIndices.size() < 3U) {
        const glm::dvec2 preservedTileOriginChartMeters = result.tileOriginChartMeters;
        result = {};
        result.tileOriginChartMeters = preservedTileOriginChartMeters;
        return result;
    }
    result.minimumElevationMeters = std::isfinite(minimumElevation) ? minimumElevation : 0.0;
    result.maximumElevationMeters = std::isfinite(maximumElevation) ? maximumElevation : 0.0;
    result.maximumOverhangHeightAboveFloorMeters = maximumOverhangHeight;
    detail::populateRockFormationTileGeologicalStructure(centerProcess, basalGrid.centerStrikeAxisChart, result);
    return result;
}

} // namespace derivean::engine::surfaceRockFormations
