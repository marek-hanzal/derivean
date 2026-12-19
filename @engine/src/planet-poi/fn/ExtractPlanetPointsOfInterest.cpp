#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-poi/fn/AssignLandmarkNames.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::planetPointOfInterest {
namespace {

struct ScoredColumn {
    std::uint32_t columnIndex = 0U;
    double score = 0.0;
};

[[nodiscard]] bool isLocalColumnExtremum(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                         std::span<const double> values, std::uint32_t columnIndex,
                                         bool findMaximum) noexcept {
    if (columnIndex >= values.size() || columnIndex >= grid.cellPolygonVertexCounts.size()) {
        return false;
    }
    const double centerValue = values[columnIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= values.size()) {
            continue;
        }
        const double neighborValue = values[neighborIndex];
        if (findMaximum ? (neighborValue > centerValue) : (neighborValue < centerValue)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] std::vector<std::uint32_t> selectSeparatedColumns(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                std::vector<ScoredColumn> candidates,
                                                                std::size_t maximumCount, double separationCosine) {
    std::ranges::sort(candidates, [](const ScoredColumn& left, const ScoredColumn& right) noexcept {
        return left.score != right.score ? (left.score > right.score) : (left.columnIndex < right.columnIndex);
    });
    std::vector<std::uint32_t> selected;
    selected.reserve(maximumCount);
    for (const auto& candidate : candidates) {
        if (selected.size() >= maximumCount) {
            break;
        }
        bool tooClose = false;
        const auto& direction = grid.cellDirections[candidate.columnIndex];
        for (const std::uint32_t chosen : selected) {
            if (core::computeDotProduct(direction, grid.cellDirections[chosen]) > separationCosine) {
                tooClose = true;
                break;
            }
        }
        if (!tooClose) {
            selected.push_back(candidate.columnIndex);
        }
    }
    return selected;
}

} // namespace

PlanetPointOfInterestCatalog extractPlanetPointsOfInterest(const planetRun::Snapshot& snapshot,
                                                           std::uint64_t planetSeed,
                                                           bool /*refineTopographicElevationsWithRegionalCascade*/,
                                                           core::WorkQueue* /*workQueue*/,
                                                           const std::function<bool()>& /*shouldCancelRefinement*/) {
    PlanetPointOfInterestCatalog catalog{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        return catalog;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t count = columns->columnCount();
    catalog.runIdentity = snapshot.runIdentity;
    catalog.matterRevision = columns->revision;

    const double separationDegrees = count <= 64U ? 20.0 : (count >= 1000U ? 6.5 : 9.0);
    const double separationCosine = std::cos(separationDegrees * std::numbers::pi / 180.0);

    std::vector<LandmarkNamingMetadata> namingMetadata;
    const auto addEntry = [&](PointOfInterestCategory category, std::uint32_t columnIndex, std::string detailSummary,
                              double primaryMetric, double prominenceScore, LandmarkNamingMetadata hint) {
        const std::string identifier = std::format("{}-{}", pointOfInterestCategoryKey(category), columnIndex);
        for (const auto& existing : catalog.pointsOfInterest) {
            if (existing.stableIdentifier == identifier) {
                return;
            }
        }
        const auto& direction = grid.cellDirections[columnIndex];
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
            {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        catalog.pointsOfInterest.push_back(PlanetPointOfInterest{
            .stableIdentifier = identifier,
            .category = category,
            .title = {},
            .detailSummary = std::move(detailSummary),
            .unitDirection = direction,
            .latitudeDegrees = geographic.latitudeDegrees,
            .longitudeDegrees = geographic.longitudeDegrees,
            .primaryMetricValue = primaryMetric,
            .prominenceScore = prominenceScore,
            .columnIndex = columnIndex,
            .isNamedLandmark = false,
        });
        namingMetadata.push_back(hint);
    };

    const auto [minTemperatureIterator, maxTemperatureIterator] =
        std::ranges::minmax_element(columns->surfaceTemperatureKelvin);
    const double temperatureSpanKelvin = *maxTemperatureIterator - *minTemperatureIterator;
    const auto [minElevationIterator, maxElevationIterator] = std::ranges::minmax_element(columns->elevationMeters);
    const double elevationSpanMeters = *maxElevationIterator - *minElevationIterator;

    if (temperatureSpanKelvin > 5.0) {
        std::vector<ScoredColumn> thermalCandidates;
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            if (isLocalColumnExtremum(grid, columns->surfaceTemperatureKelvin, columnIndex, true)) {
                thermalCandidates.push_back({columnIndex, columns->surfaceTemperatureKelvin[columnIndex]});
            }
        }
        for (const std::uint32_t columnIndex :
             selectSeparatedColumns(grid, std::move(thermalCandidates), 6U, separationCosine)) {
            addEntry(PointOfInterestCategory::Anomaly, columnIndex,
                     std::format("Thermal peak · {:.0f} K", columns->surfaceTemperatureKelvin[columnIndex]),
                     columns->surfaceTemperatureKelvin[columnIndex], 1.5,
                     LandmarkNamingMetadata{.isThermalAnomaly = true});
        }
    }

    if (elevationSpanMeters > 20.0) {
        std::vector<ScoredColumn> peakCandidates;
        std::vector<ScoredColumn> basinCandidates;
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            if (isLocalColumnExtremum(grid, columns->elevationMeters, columnIndex, true)) {
                peakCandidates.push_back({columnIndex, columns->elevationMeters[columnIndex]});
            }
            if (isLocalColumnExtremum(grid, columns->elevationMeters, columnIndex, false)) {
                basinCandidates.push_back({columnIndex, -columns->elevationMeters[columnIndex]});
            }
        }
        const auto selectedPeaks = selectSeparatedColumns(grid, std::move(peakCandidates), 8U, separationCosine);
        for (std::size_t index = 0U; index < selectedPeaks.size(); ++index) {
            const std::uint32_t columnIndex = selectedPeaks[index];
            addEntry(PointOfInterestCategory::Peak, columnIndex,
                     std::format("{:+.0f} m", columns->elevationMeters[columnIndex]),
                     columns->elevationMeters[columnIndex], 1.6,
                     LandmarkNamingMetadata{.isHighestSummit = (index == 0U)});
        }
        for (const std::uint32_t columnIndex :
             selectSeparatedColumns(grid, std::move(basinCandidates), 8U, separationCosine)) {
            addEntry(PointOfInterestCategory::Basin, columnIndex,
                     std::format("{:+.0f} m", columns->elevationMeters[columnIndex]),
                     columns->elevationMeters[columnIndex], 1.3, LandmarkNamingMetadata{.isRiftBasin = true});
        }
    }

    assignDeterministicLandmarkNames(catalog.pointsOfInterest, namingMetadata, planetSeed);
    return catalog;
}

} // namespace derivean::engine::planetPointOfInterest
