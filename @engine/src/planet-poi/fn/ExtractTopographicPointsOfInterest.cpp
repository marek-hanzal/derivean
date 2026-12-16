// Cohesive authoritative L_surface topographic POI extractor (~270 lines): mines local Peak & Basin extrema
// directly on CrustalSurfaceState::surfaceElevationMeters using UnifiedAuthoritativeElevationSampler.
#include "planet-poi/fn/ExtractTopographicPointsOfInterest.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-poi/fn/PointOfInterestSelectionHelpers.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <glm/vec3.hpp>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::planetPointOfInterest {
namespace {

constexpr double minimumTopographicReliefSpanMeters = 25.0;

struct ScoredSurfaceCellCandidate {
    std::uint32_t cellIndex = 0U;
    double score = 0.0;
};

[[nodiscard]] bool isLocalSurfaceCellExtremum(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                              std::span<const float> elevationsMeters, std::uint32_t cellIndex,
                                              bool findMaximum) noexcept {
    const double centerElevation = static_cast<double>(elevationsMeters[cellIndex]);
    if (!std::isfinite(centerElevation)) {
        return false;
    }
    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
    bool hasStrictNeighborContrast = false;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= elevationsMeters.size()) {
            continue;
        }
        const double neighborElevation = static_cast<double>(elevationsMeters[neighborIndex]);
        if (!std::isfinite(neighborElevation)) {
            continue;
        }
        if (findMaximum ? (neighborElevation > centerElevation) : (neighborElevation < centerElevation)) {
            return false;
        }
        if (findMaximum ? (neighborElevation < centerElevation) : (neighborElevation > centerElevation)) {
            hasStrictNeighborContrast = true;
        }
    }
    return hasStrictNeighborContrast;
}

[[nodiscard]] std::vector<std::uint32_t> selectSeparatedSurfaceCells(
    std::vector<ScoredSurfaceCellCandidate> candidates, const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    std::size_t maximumCount, double minimumSeparationCosine) {
    std::ranges::sort(candidates, [](const ScoredSurfaceCellCandidate& left, const ScoredSurfaceCellCandidate& right) {
        if (left.score != right.score) {
            return left.score > right.score;
        }
        return left.cellIndex < right.cellIndex;
    });
    std::vector<std::uint32_t> selected;
    selected.reserve(maximumCount);
    for (const ScoredSurfaceCellCandidate& candidate : candidates) {
        if (selected.size() >= maximumCount) {
            break;
        }
        const auto& direction = surfaceGrid.cellDirections[candidate.cellIndex];
        const bool tooClose = std::ranges::any_of(selected, [&](std::uint32_t pickedCell) {
            return pickedCell == candidate.cellIndex ||
                   core::computeDotProduct(surfaceGrid.cellDirections[pickedCell], direction) > minimumSeparationCosine;
        });
        if (!tooClose) {
            selected.push_back(candidate.cellIndex);
        }
    }
    return selected;
}

void pushTopographicEntry(PointOfInterestCategory category, std::string identifier,
                          const core::Vector3Double& direction, std::uint32_t parentColumnIndex,
                          std::string detailSummary, double elevationMeters, double prominenceScore,
                          LandmarkNamingMetadata hint, std::vector<PlanetPointOfInterest>& pointsOfInterestOut,
                          std::vector<LandmarkNamingMetadata>& namingMetadataOut) {
    for (const auto& existing : pointsOfInterestOut) {
        if (existing.stableIdentifier == identifier) {
            return;
        }
    }
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    pointsOfInterestOut.push_back(PlanetPointOfInterest{
        .stableIdentifier = std::move(identifier),
        .category = category,
        .title = {},
        .detailSummary = std::move(detailSummary),
        .unitDirection = direction,
        .latitudeDegrees = geographic.latitudeDegrees,
        .longitudeDegrees = geographic.longitudeDegrees,
        .primaryMetricValue = elevationMeters,
        .prominenceScore = prominenceScore,
        .columnIndex = parentColumnIndex,
        .isNamedLandmark = false,
    });
    namingMetadataOut.push_back(hint);
}

} // namespace

void appendTopographicPointsOfInterest(const planetRun::Snapshot& snapshot, const ColumnSurfaceStatistics& statistics,
                                       double separationCosine, std::vector<PlanetPointOfInterest>& pointsOfInterestOut,
                                       std::vector<LandmarkNamingMetadata>& namingMetadataOut) {
    using simulation::crustalTectonics::FaultRegime;
    const auto& samples = statistics.samples;

    // Authoritative L_surface path: mine extrema, prominence, and exact displayed elevation directly on the
    // high-resolution crustal grid used identically by 3D rendering, Jolt collision, landing, and local fluid beds.
    const auto elevationSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(snapshot);
    if (elevationSampler.active && elevationSampler.surfaceGrid && elevationSampler.mantleMapping &&
        elevationSampler.crustalSurface != nullptr) {
        const auto& surfaceGrid = *elevationSampler.surfaceGrid;
        const auto& mapping = *elevationSampler.mantleMapping;
        const auto& elevations = elevationSampler.crustalSurface->surfaceElevationMeters;
        const std::uint32_t cellCount = surfaceGrid.totalCellCount;
        if (cellCount == 0U || elevations.size() != cellCount) {
            return;
        }

        double elevationSum = 0.0;
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double elevation =
                std::isfinite(elevations[cellIndex]) ? static_cast<double>(elevations[cellIndex]) : 0.0;
            elevationSum += elevation;
            minimumElevation = std::min(minimumElevation, elevation);
            maximumElevation = std::max(maximumElevation, elevation);
        }
        const double elevationSpanMeters = std::max(0.0, maximumElevation - minimumElevation);
        if (!(elevationSpanMeters > minimumTopographicReliefSpanMeters)) {
            return;
        }
        const double meanElevationMeters = elevationSum / static_cast<double>(cellCount);
        double elevationVariance = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double elevation =
                std::isfinite(elevations[cellIndex]) ? static_cast<double>(elevations[cellIndex]) : 0.0;
            const double delta = elevation - meanElevationMeters;
            elevationVariance += delta * delta;
        }
        const double standardDeviationMeters = std::sqrt(elevationVariance / static_cast<double>(cellCount));

        std::vector<ScoredSurfaceCellCandidate> peakCandidates;
        std::vector<ScoredSurfaceCellCandidate> basinCandidates;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double elevation =
                std::isfinite(elevations[cellIndex]) ? static_cast<double>(elevations[cellIndex]) : 0.0;
            if (elevation > meanElevationMeters &&
                isLocalSurfaceCellExtremum(surfaceGrid, elevations, cellIndex, true)) {
                peakCandidates.push_back({cellIndex, elevation});
            } else if (elevation < meanElevationMeters &&
                       isLocalSurfaceCellExtremum(surfaceGrid, elevations, cellIndex, false)) {
                const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
                const bool isRift =
                    parentColumn < samples.size() && samples[parentColumn].faultRegime == FaultRegime::normal;
                basinCandidates.push_back({cellIndex, -elevation + (isRift ? 250.0 : 0.0)});
            }
        }

        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        const auto peakCells =
            selectSeparatedSurfaceCells(std::move(peakCandidates), surfaceGrid, 10U, separationCosine);
        for (std::size_t index = 0U; index < peakCells.size(); ++index) {
            const std::uint32_t cellIndex = peakCells[index];
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double sampledElevationMeters = elevationSampler.sampleElevationMeters(
                {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, triangleHint);
            const double prominence = standardDeviationMeters > 1.0
                                          ? ((sampledElevationMeters - meanElevationMeters) / standardDeviationMeters)
                                          : 0.0;
            const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
            pushTopographicEntry(
                PointOfInterestCategory::Peak,
                std::format("{}-{}", pointOfInterestCategoryKey(PointOfInterestCategory::Peak), cellIndex), direction,
                parentColumn, formatSignedElevation(sampledElevationMeters), sampledElevationMeters, prominence,
                LandmarkNamingMetadata{.isHighestSummit = (index == 0U)}, pointsOfInterestOut, namingMetadataOut);
        }

        const auto basinCells =
            selectSeparatedSurfaceCells(std::move(basinCandidates), surfaceGrid, 10U, separationCosine);
        for (const std::uint32_t cellIndex : basinCells) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double sampledElevationMeters = elevationSampler.sampleElevationMeters(
                {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, triangleHint);
            const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
            const bool isRift =
                parentColumn < samples.size() && samples[parentColumn].faultRegime == FaultRegime::normal;
            const double prominence = (standardDeviationMeters > 1.0
                                           ? ((meanElevationMeters - sampledElevationMeters) / standardDeviationMeters)
                                           : 0.0) +
                                      (isRift ? 0.5 : 0.0);
            pushTopographicEntry(
                PointOfInterestCategory::Basin,
                std::format("{}-{}", pointOfInterestCategoryKey(PointOfInterestCategory::Basin), cellIndex), direction,
                parentColumn,
                isRift ? (formatSignedElevation(sampledElevationMeters) + " · Normal rift")
                       : formatSignedElevation(sampledElevationMeters),
                sampledElevationMeters, prominence, LandmarkNamingMetadata{.isRiftBasin = isRift}, pointsOfInterestOut,
                namingMetadataOut);
        }
        return;
    }

    // Coarse fallback strictly for minimal synthetic test fixtures that lack CrustalSurfaceState.
    const auto& grid = *snapshot.sample->matter->grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    if (!(statistics.elevationSpanMeters > minimumTopographicReliefSpanMeters)) {
        return;
    }
    std::vector<ScoredColumnCandidate> peakCandidates;
    std::vector<ScoredColumnCandidate> basinCandidates;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const bool isRift = samples[column].faultRegime == FaultRegime::normal;
        if (samples[column].elevationMeters > statistics.meanElevationMeters &&
            isLocalColumnExtremum(grid, samples, column, &ColumnSurfaceSample::elevationMeters, true)) {
            peakCandidates.push_back({column, samples[column].elevationMeters});
        } else if (samples[column].elevationMeters < statistics.meanElevationMeters &&
                   (isRift ||
                    isLocalColumnExtremum(grid, samples, column, &ColumnSurfaceSample::elevationMeters, false))) {
            basinCandidates.push_back({column, -samples[column].elevationMeters + (isRift ? 1500.0 : 0.0)});
        }
    }
    const auto peakColumns = selectSeparatedColumns(std::move(peakCandidates), samples, 10U, separationCosine);
    for (std::size_t index = 0U; index < peakColumns.size(); ++index) {
        const std::uint32_t column = peakColumns[index];
        const double elevation = samples[column].elevationMeters;
        const double prominence =
            statistics.elevationStandardDeviationMeters > 1.0
                ? ((elevation - statistics.meanElevationMeters) / statistics.elevationStandardDeviationMeters)
                : 0.0;
        pushTopographicEntry(PointOfInterestCategory::Peak,
                             std::format("{}-{}", pointOfInterestCategoryKey(PointOfInterestCategory::Peak), column),
                             samples[column].unitDirection, column, formatSignedElevation(elevation), elevation,
                             prominence, LandmarkNamingMetadata{.isHighestSummit = (index == 0U)}, pointsOfInterestOut,
                             namingMetadataOut);
    }
    for (const std::uint32_t column :
         selectSeparatedColumns(std::move(basinCandidates), samples, 10U, separationCosine)) {
        const bool isRift = samples[column].faultRegime == FaultRegime::normal;
        const double elevation = samples[column].elevationMeters;
        const double prominence =
            (statistics.elevationStandardDeviationMeters > 1.0
                 ? ((statistics.meanElevationMeters - elevation) / statistics.elevationStandardDeviationMeters)
                 : 0.0) +
            (isRift ? 0.5 : 0.0);
        pushTopographicEntry(PointOfInterestCategory::Basin,
                             std::format("{}-{}", pointOfInterestCategoryKey(PointOfInterestCategory::Basin), column),
                             samples[column].unitDirection, column,
                             isRift ? (formatSignedElevation(elevation) + " · Normal rift")
                                    : formatSignedElevation(elevation),
                             elevation, prominence, LandmarkNamingMetadata{.isRiftBasin = isRift}, pointsOfInterestOut,
                             namingMetadataOut);
    }
}

} // namespace derivean::engine::planetPointOfInterest
