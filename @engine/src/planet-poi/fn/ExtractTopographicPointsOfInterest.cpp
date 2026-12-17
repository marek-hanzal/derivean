// Cohesive authoritative L_surface topographic POI extractor (349 lines): mines local Peak & Basin extrema
// directly on CrustalSurfaceState::surfaceElevationMeters with optional parallel UnifiedAuthoritativeElevationSampler
// Stage-C refinement and a fast zero-cascade authoritative L_surface mode for real-time Deep-Time map updates.
#include "planet-poi/fn/ExtractTopographicPointsOfInterest.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-poi/fn/PointOfInterestSelectionHelpers.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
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
                                       std::vector<LandmarkNamingMetadata>& namingMetadataOut,
                                       bool refineTopographicElevationsWithRegionalCascade, core::WorkQueue* workQueue,
                                       const std::function<bool()>& shouldCancelRefinement) {
    using simulation::crustalTectonics::FaultRegime;
    const auto& samples = statistics.samples;

    // Authoritative L_surface path: mine extrema directly on the high-resolution crustal grid. When regional cascade
    // refinement is requested, evaluate exact Stage-C displayed elevations (parallelized when workQueue is supplied);
    // otherwise read authoritative L_surface elevations directly for sub-25 ms live Deep-Time map turnaround.
    surfaceExplorer::UnifiedAuthoritativeElevationSampler elevationSampler{};
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface = nullptr;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGridHandle;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMappingHandle;
    if (refineTopographicElevationsWithRegionalCascade) {
        elevationSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(snapshot);
        if (elevationSampler.active && elevationSampler.surfaceGrid && elevationSampler.mantleMapping &&
            elevationSampler.crustalSurface != nullptr) {
            crustalSurface = elevationSampler.crustalSurface;
            surfaceGridHandle = elevationSampler.surfaceGrid;
            mantleMappingHandle = elevationSampler.mantleMapping;
        }
    } else if (surfaceExplorer::hasUsableCrustalSurfaceState(snapshot)) {
        const auto* crustal = surfaceExplorer::findAuthoritativeCrustalSurfaceState(snapshot);
        const auto& matter = *snapshot.sample->matter;
        const auto hierarchy = simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustal->subdivisionLevel);
        const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustal->mantleSubdivisionLevel, crustal->subdivisionLevel);
        if (hierarchy && mapping && !hierarchy->gridsByLevel.empty() &&
            hierarchy->gridsByLevel.back()->totalCellCount == crustal->cellCount &&
            mapping->surfaceCellCount == crustal->cellCount &&
            mapping->mantleColumnCount == matter.grid->totalCellCount) {
            crustalSurface = crustal;
            surfaceGridHandle = hierarchy->gridsByLevel.back();
            mantleMappingHandle = mapping;
        }
    }

    if (crustalSurface != nullptr && surfaceGridHandle && mantleMappingHandle) {
        const auto& surfaceGrid = *surfaceGridHandle;
        const auto& mapping = *mantleMappingHandle;
        const auto& elevations = crustalSurface->surfaceElevationMeters;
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

        const auto peakCells =
            selectSeparatedSurfaceCells(std::move(peakCandidates), surfaceGrid, 10U, separationCosine);
        const auto basinCells =
            selectSeparatedSurfaceCells(std::move(basinCandidates), surfaceGrid, 10U, separationCosine);
        const std::size_t peakCount = peakCells.size();
        const std::size_t totalProbeCount = peakCount + basinCells.size();
        std::vector<double> sampledElevationsMeters(totalProbeCount, 0.0);

        if (!refineTopographicElevationsWithRegionalCascade) {
            for (std::size_t probeIndex = 0U; probeIndex < totalProbeCount; ++probeIndex) {
                const std::uint32_t cellIndex =
                    probeIndex < peakCount ? peakCells[probeIndex] : basinCells[probeIndex - peakCount];
                const float rawElevation = elevations[cellIndex];
                sampledElevationsMeters[probeIndex] =
                    std::isfinite(rawElevation) ? static_cast<double>(rawElevation) : 0.0;
            }
        } else if (workQueue != nullptr && totalProbeCount >= 2U) {
            workQueue->runBatch(totalProbeCount, [&](std::size_t probeIndex) {
                if (shouldCancelRefinement && shouldCancelRefinement()) {
                    return;
                }
                const std::uint32_t cellIndex =
                    probeIndex < peakCount ? peakCells[probeIndex] : basinCells[probeIndex - peakCount];
                const auto& direction = surfaceGrid.cellDirections[cellIndex];
                auto localSampler = elevationSampler;
                if (localSampler.regionalCascadeCache != nullptr) {
                    localSampler.regionalCascadeCache =
                        std::make_shared<regionalCrustCascade::RegionalCrustCascadeCache>();
                }
                std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
                sampledElevationsMeters[probeIndex] = localSampler.sampleElevationMeters(
                    {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, triangleHint);
            });
        } else {
            std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
            for (std::size_t probeIndex = 0U; probeIndex < totalProbeCount; ++probeIndex) {
                if (shouldCancelRefinement && shouldCancelRefinement()) {
                    break;
                }
                const std::uint32_t cellIndex =
                    probeIndex < peakCount ? peakCells[probeIndex] : basinCells[probeIndex - peakCount];
                const auto& direction = surfaceGrid.cellDirections[cellIndex];
                sampledElevationsMeters[probeIndex] = elevationSampler.sampleElevationMeters(
                    {direction.coordinateX, direction.coordinateY, direction.coordinateZ}, triangleHint);
            }
        }

        if (shouldCancelRefinement && shouldCancelRefinement()) {
            return;
        }

        for (std::size_t index = 0U; index < peakCount; ++index) {
            const std::uint32_t cellIndex = peakCells[index];
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double sampledElevationMeters = sampledElevationsMeters[index];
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

        for (std::size_t index = 0U; index < basinCells.size(); ++index) {
            const std::uint32_t cellIndex = basinCells[index];
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double sampledElevationMeters = sampledElevationsMeters[peakCount + index];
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
