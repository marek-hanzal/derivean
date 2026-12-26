#include "surface-rock-formations/fn/BuildRockFormationTileMesh.hpp"

#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "math/fn/Smoothstep.hpp"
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

namespace derivean::engine::surfaceRockFormations {
namespace {

[[nodiscard]] float evaluateRockFormationVertexOcclusion(const PreparedRockFormationColumn& vertexColumn,
                                                         double floorElevationMeters, double floorSlopeEast,
                                                         double floorSlopeSouth, double vertexElevation,
                                                         glm::vec3 unitNormal, double ceilingCutoffElevation) noexcept {
    const glm::dvec3 rawDirection = 0.75 * glm::dvec3{0.0, 1.0, 0.0} + 0.25 * glm::dvec3(unitNormal);
    const double directionLength = glm::length(rawDirection);
    const glm::dvec3 probeDirection =
        directionLength > 1.0e-6 ? (rawDirection / directionLength) : glm::dvec3{0.0, 1.0, 0.0};
    double accumulatedOcclusion = 0.0;
    for (std::size_t tapIndex = 0U; tapIndex < rockFormationOcclusionTapDistancesMeters.size(); ++tapIndex) {
        const double distanceMeters = rockFormationOcclusionTapDistancesMeters[tapIndex];
        const glm::dvec3 offsetMeters = probeDirection * distanceMeters;
        if (vertexElevation + offsetMeters.y >= ceilingCutoffElevation) {
            continue;
        }
        const double floorOffset = offsetMeters.x * floorSlopeEast + offsetMeters.z * floorSlopeSouth;
        const double signedDistance = evaluatePreparedRockFormationColumnOffsetDistanceMeters(
            vertexColumn, offsetMeters, floorOffset, vertexElevation);
        const double normalizedClearance = std::clamp(signedDistance / distanceMeters, 0.0, 1.0);
        accumulatedOcclusion += rockFormationOcclusionTapWeights[tapIndex] * (1.0 - normalizedClearance);
    }

    // Short concave-crevice probe deepens dihedral rock cracks and undercut corners without darkening flat roofs.
    double creviceOcclusion = 0.0;
    const glm::dvec3 rawCreviceDirection = 0.35 * glm::dvec3{0.0, 1.0, 0.0} + 0.65 * glm::dvec3(unitNormal);
    const double creviceLength = glm::length(rawCreviceDirection);
    if (creviceLength > 1.0e-6) {
        const glm::dvec3 creviceOffset = (rawCreviceDirection / creviceLength) * rockFormationCreviceTapDistanceMeters;
        if (vertexElevation + creviceOffset.y < ceilingCutoffElevation) {
            const double creviceFloorOffset = creviceOffset.x * floorSlopeEast + creviceOffset.z * floorSlopeSouth;
            const double creviceDistance = evaluatePreparedRockFormationColumnOffsetDistanceMeters(
                vertexColumn, creviceOffset, creviceFloorOffset, vertexElevation);
            const double creviceClearance =
                std::clamp(creviceDistance / rockFormationCreviceTapDistanceMeters, 0.0, 1.0);
            creviceOcclusion = 0.55 * (1.0 - creviceClearance);
        }
    }

    // Basal contact ambient occlusion grounds 3D rock roots smoothly into surrounding soil/talus near the terrain
    // floor.
    const double heightAboveFloorMeters = vertexElevation - floorElevationMeters;
    const double basalProximity = 1.0 - simulation::math::evaluateSmoothStep(
                                            -0.15, rockFormationBasalContactHeightMeters, heightAboveFloorMeters);
    const double wallOrientationWeight = 1.0 - 0.35 * std::clamp(static_cast<double>(unitNormal.y), 0.0, 1.0);
    const double basalContactOcclusion =
        rockFormationBasalContactMaximumOcclusion * basalProximity * wallOrientationWeight;

    const double downwardFacingBoost = std::clamp(-static_cast<double>(unitNormal.y), 0.0, 1.0) * 0.45;
    const double overhangAndCreviceOcclusion = std::max({accumulatedOcclusion, downwardFacingBoost, creviceOcclusion});
    const double combinedOcclusion = 1.0 - (1.0 - overhangAndCreviceOcclusion) * (1.0 - basalContactOcclusion);
    return static_cast<float>(std::clamp(combinedOcclusion, 0.0, 1.0));
}

} // namespace

RockFormationTileMesh buildRockFormationTileMesh(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const RockFormationTileKey& tileKey,
    const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters) {
    RockFormationTileMesh result{};
    result.tileOriginChartMeters = {
        static_cast<double>(tileKey.tileIndexX) * rockFormationTileSizeMeters,
        static_cast<double>(tileKey.tileIndexZ) * rockFormationTileSizeMeters,
    };
    if (!surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary) || !planetary.processFields.valid ||
        !(radiusMeters > 0.0)) {
        return result;
    }

    double cellSpacingMeters = rockFormationLevelOfDetailZeroCellSpacingMeters;
    std::uint32_t interiorCellsPerSide = rockFormationLevelOfDetailZeroInteriorCellsPerSide;
    if (tileKey.levelOfDetail >= 2U) {
        cellSpacingMeters = rockFormationLevelOfDetailTwoCellSpacingMeters;
        interiorCellsPerSide = rockFormationLevelOfDetailTwoInteriorCellsPerSide;
    } else if (tileKey.levelOfDetail == 1U) {
        cellSpacingMeters = rockFormationLevelOfDetailOneCellSpacingMeters;
        interiorCellsPerSide = rockFormationLevelOfDetailOneInteriorCellsPerSide;
    }

    constexpr std::uint32_t margin = rockFormationHorizontalGhostCellMargin;
    const std::uint32_t cellCountHorizontal = interiorCellsPerSide + 2U * margin;
    const double ghostMarginMeters = static_cast<double>(margin) * cellSpacingMeters;
    const glm::dvec2 gridOriginChartMeters = result.tileOriginChartMeters - glm::dvec2{ghostMarginMeters};
    const double basalPaddingMeters = std::max(ghostMarginMeters, detail::rockFormationBasalGridSpacingMeters);

    const surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle =
        (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid) ? sharedSingleTriangle : nullptr;
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        (sharedRegionalCraters != nullptr && sharedRegionalCraters->valid) ? sharedRegionalCraters : nullptr;
    surfaceExplorer::SingleDelaunayTriangleRegion localSingleTriangle{};
    simulation::crustalImpacts::RegionalImpactCraterSet localRegionalCraters{};
    if (activeSingleTriangle == nullptr || activeRegionalCraters == nullptr) {
        const glm::dvec2 paddedMinimum = result.tileOriginChartMeters - glm::dvec2{basalPaddingMeters};
        const glm::dvec2 paddedMaximum =
            result.tileOriginChartMeters + glm::dvec2{rockFormationTileSizeMeters + basalPaddingMeters};
        surfaceExplorer::prepareChartRegionImpactCraters(
            planetary, explorer, radiusMeters, paddedMinimum, paddedMaximum, localRegionalCraters, nullptr,
            activeSingleTriangle == nullptr ? &localSingleTriangle : nullptr);
        if (activeSingleTriangle == nullptr && localSingleTriangle.valid) {
            activeSingleTriangle = &localSingleTriangle;
        }
        if (activeRegionalCraters == nullptr && localRegionalCraters.valid) {
            activeRegionalCraters = &localRegionalCraters;
        }
    }

    const detail::RockFormationBasalColumnGrid basalGrid = detail::sampleRockFormationBasalColumnGrid(
        explorer, planetary, radiusMeters, result.tileOriginChartMeters, cellSpacingMeters, activeSingleTriangle,
        activeRegionalCraters, ghostMarginMeters);
    if (!basalGrid.hasAnyActiveFormation || !std::isfinite(basalGrid.minimumFloorElevationMeters) ||
        !std::isfinite(basalGrid.maximumFloorElevationMeters)) {
        return result;
    }

    // Snap vertical origin to an exact multiple of cellSpacingMeters so adjacent tiles share identical 3D grid planes.
    const double originElevationMeters =
        std::floor((basalGrid.minimumFloorElevationMeters - rockFormationBaseBurialMeters -
                    rockFormationVerticalGridMarginMeters) /
                   cellSpacingMeters) *
        cellSpacingMeters;
    const double topElevationMeters =
        std::ceil((basalGrid.maximumFloorElevationMeters + basalGrid.maximumFormationHeightMeters +
                   rockFormationVerticalGridMarginMeters) /
                  cellSpacingMeters) *
        cellSpacingMeters;
    const auto cellCountVertical = static_cast<std::uint32_t>(
        std::clamp(std::llround((topElevationMeters - originElevationMeters) / cellSpacingMeters), 2LL,
                   static_cast<long long>(rockFormationMaximumVerticalCells)));

    const dualContouring::DualContouringGridSpecification specification{
        .originMeters = {gridOriginChartMeters.x, originElevationMeters, gridOriginChartMeters.y},
        .cellSpacingMeters = cellSpacingMeters,
        .cellCountX = cellCountHorizontal,
        .cellCountY = cellCountVertical,
        .cellCountZ = cellCountHorizontal,
        .horizontalInteriorCellMargin = margin,
        .relativeSingularValueThreshold = dualContouring::defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = rockFormationCreaseSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    const dualContouring::HermiteSampledGrid sampledGrid =
        detail::sampleRockFormationHermiteGrid(specification, basalGrid, planetary.planetSeed);
    const dualContouring::DualContouringMesh extracted = dualContouring::extractDualContouringMesh(sampledGrid);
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
    result.triangleIndices = extracted.triangleIndices;

    const double ceilingCutoffElevation =
        basalGrid.maximumFloorElevationMeters + basalGrid.maximumFormationHeightMeters + 0.5;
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
            cachedGeometry =
                detail::interpolateRockFormationBasalGeometry(basalGrid, {chartPosition.x, chartPosition.z});
            cachedOptics = detail::interpolateRockFormationBasalOptics(basalGrid, {chartPosition.x, chartPosition.z});
            cachedColumn = prepareRockFormationColumn(
                {chartPosition.x, chartPosition.z}, cachedGeometry.floorElevationMeters, cachedGeometry.provinceWeights,
                cachedGeometry.strikeAxisChart, planetary.planetSeed);
            hasCachedPosition = true;
        }
        const float strataBand = static_cast<float>(
            1.0 + 0.08 * detail::evaluateSteppedStrataOffsetMeters(chartPosition.y, 2.35, 0.0, 1.0,
                                                                   planetary.planetSeed ^ 0x517CC1B727220A95ULL));
        result.chartPositionsMeters.push_back(chartPosition);
        result.unitNormalsChart.push_back(vertex.unitNormal);
        result.matteAlbedoRgb.push_back(
            glm::clamp(cachedOptics.rockAlbedoRgb * strataBand, glm::vec3{0.02f}, glm::vec3{0.94f}));
        result.roofOcclusion.push_back(evaluateRockFormationVertexOcclusion(
            cachedColumn, cachedGeometry.floorElevationMeters, cachedGeometry.floorSlopeEast,
            cachedGeometry.floorSlopeSouth, chartPosition.y, vertex.unitNormal, ceilingCutoffElevation));
        result.surfaceTemperatureKelvin.push_back(cachedOptics.surfaceTemperatureKelvin);
        result.opticalProperties.push_back(cachedOptics.opticalProperties);
        minimumElevation = std::min(minimumElevation, chartPosition.y);
        maximumElevation = std::max(maximumElevation, chartPosition.y);
        if (vertex.unitNormal.y < -0.35f) {
            maximumOverhangHeight =
                std::max(maximumOverhangHeight, chartPosition.y - cachedOptics.floorElevationMeters);
        }
    }

    result.minimumElevationMeters = std::isfinite(minimumElevation) ? minimumElevation : 0.0;
    result.maximumElevationMeters = std::isfinite(maximumElevation) ? maximumElevation : 0.0;
    result.maximumOverhangHeightAboveFloorMeters = maximumOverhangHeight;
    detail::populateRockFormationTileGeologicalStructure(basalGrid.centerProcessSample, basalGrid.centerStrikeAxisChart,
                                                         result);
    return result;
}

} // namespace derivean::engine::surfaceRockFormations
