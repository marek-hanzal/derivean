#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-poi/fn/AssignLandmarkNames.hpp"
#include "planet-poi/fn/InternalPointOfInterestScoring.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::planetPointOfInterest {
namespace {

[[nodiscard]] double computeFiniteColumnSpan(std::span<const double> values) noexcept {
    double minimumFinite = std::numeric_limits<double>::infinity();
    double maximumFinite = -std::numeric_limits<double>::infinity();
    bool foundFinite = false;
    for (const double value : values) {
        if (!std::isfinite(value)) {
            continue;
        }
        minimumFinite = std::min(minimumFinite, value);
        maximumFinite = std::max(maximumFinite, value);
        foundFinite = true;
    }
    if (!foundFinite) {
        return 0.0;
    }
    const double span = maximumFinite - minimumFinite;
    return std::isfinite(span) ? span : 0.0;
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
        const stringIdentifier::StringIdentifier identifier = stringIdentifier::combineStringIdentifierWithInteger(
            pointOfInterestCategoryStringIdentifier(category), columnIndex);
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

    // 1. Constructive magmatic edifices and localized eruptive surface vents (suppressed on uniform magma oceans).
    std::vector<detail::MagmaticActivitySummary> magmaticSummaries;
    const std::vector<double> magmaticScores = detail::computeMagmaticCenterScores(*columns, magmaticSummaries);
    std::vector<detail::ScoredColumn> magmaticCandidates;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (magmaticScores[columnIndex] > 0.0 &&
            detail::isLocalColumnExtremum(grid, magmaticScores, columnIndex, true)) {
            magmaticCandidates.push_back({columnIndex, magmaticScores[columnIndex]});
        }
    }
    for (const std::uint32_t columnIndex :
         detail::selectSeparatedColumns(grid, std::move(magmaticCandidates), 8U, separationCosine)) {
        const detail::MagmaticActivitySummary& summary = magmaticSummaries[columnIndex];
        std::string detailText;
        double primaryMetric = summary.totalEdificeMeters;
        if (summary.totalEdificeMeters >= detail::minimumEdificeThicknessMeters && summary.isActiveVent) {
            detailText = std::format("Active vent · {:.0f} m edifice · {:.0f} K", summary.totalEdificeMeters,
                                     summary.surfaceTemperatureKelvin);
        } else if (summary.totalEdificeMeters >= detail::minimumEdificeThicknessMeters) {
            detailText = std::format("{} edifice · {:.0f} m",
                                     summary.felsicEdificeMeters > summary.maficEdificeMeters ? "Felsic" : "Mafic",
                                     summary.totalEdificeMeters);
        } else {
            detailText = std::format("Magmatic vent · {:.0f} K · {:.0f}% melt", summary.surfaceTemperatureKelvin,
                                     100.0 * summary.liquidFraction);
            primaryMetric = summary.surfaceTemperatureKelvin;
        }
        addEntry(PointOfInterestCategory::Volcano, columnIndex, std::move(detailText), primaryMetric,
                 summary.isActiveVent ? 1.8 : 1.65,
                 LandmarkNamingMetadata{.isActiveVolcanicVent = summary.isActiveVent});
    }

    // 2. Active brittle fault belts and high-relief fracture scarps derived from authoritative deformation & damage.
    std::vector<detail::BrittleFaultZoneSummary> faultSummaries;
    const std::vector<double> faultScores = detail::computeBrittleFaultZoneScores(*columns, faultSummaries);
    std::vector<detail::ScoredColumn> faultCandidates;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (faultScores[columnIndex] > 0.0 && detail::isLocalColumnExtremum(grid, faultScores, columnIndex, true)) {
            faultCandidates.push_back({columnIndex, faultScores[columnIndex]});
        }
    }
    for (const std::uint32_t columnIndex :
         detail::selectSeparatedColumns(grid, std::move(faultCandidates), 8U, separationCosine)) {
        const detail::BrittleFaultZoneSummary& summary = faultSummaries[columnIndex];
        addEntry(PointOfInterestCategory::Fault, columnIndex,
                 std::format("{} · {:.0f}% damage · {:.0f} m relief", summary.regimeLabel, 100.0 * summary.damage,
                             summary.reliefContrastMeters),
                 summary.damage, 1.55, LandmarkNamingMetadata{});
    }

    const std::size_t activeColumnCount = static_cast<std::size_t>(count);
    const std::size_t temperatureCount = std::min(columns->surfaceTemperatureKelvin.size(), activeColumnCount);
    const std::size_t elevationCount = std::min(columns->elevationMeters.size(), activeColumnCount);
    const double temperatureSpanKelvin =
        computeFiniteColumnSpan(std::span<const double>{columns->surfaceTemperatureKelvin}.first(temperatureCount));
    const double elevationSpanMeters =
        computeFiniteColumnSpan(std::span<const double>{columns->elevationMeters}.first(elevationCount));

    if (temperatureSpanKelvin > 5.0) {
        std::vector<detail::ScoredColumn> thermalCandidates;
        for (std::uint32_t columnIndex = 0U; columnIndex < static_cast<std::uint32_t>(temperatureCount);
             ++columnIndex) {
            if (detail::isLocalColumnExtremum(grid, columns->surfaceTemperatureKelvin, columnIndex, true)) {
                thermalCandidates.push_back({columnIndex, columns->surfaceTemperatureKelvin[columnIndex]});
            }
        }
        for (const std::uint32_t columnIndex :
             detail::selectSeparatedColumns(grid, std::move(thermalCandidates), 6U, separationCosine)) {
            addEntry(PointOfInterestCategory::Anomaly, columnIndex,
                     std::format("Thermal peak · {:.0f} K", columns->surfaceTemperatureKelvin[columnIndex]),
                     columns->surfaceTemperatureKelvin[columnIndex], 1.5,
                     LandmarkNamingMetadata{.isThermalAnomaly = true});
        }
    }

    if (elevationSpanMeters > 20.0) {
        std::vector<detail::ScoredColumn> peakCandidates;
        std::vector<detail::ScoredColumn> basinCandidates;
        for (std::uint32_t columnIndex = 0U; columnIndex < static_cast<std::uint32_t>(elevationCount); ++columnIndex) {
            if (detail::isLocalColumnExtremum(grid, columns->elevationMeters, columnIndex, true)) {
                peakCandidates.push_back({columnIndex, columns->elevationMeters[columnIndex]});
            }
            if (detail::isLocalColumnExtremum(grid, columns->elevationMeters, columnIndex, false)) {
                basinCandidates.push_back({columnIndex, -columns->elevationMeters[columnIndex]});
            }
        }
        const auto selectedPeaks =
            detail::selectSeparatedColumns(grid, std::move(peakCandidates), 8U, separationCosine);
        for (std::size_t index = 0U; index < selectedPeaks.size(); ++index) {
            const std::uint32_t columnIndex = selectedPeaks[index];
            addEntry(PointOfInterestCategory::Peak, columnIndex,
                     std::format("{:+.0f} m", columns->elevationMeters[columnIndex]),
                     columns->elevationMeters[columnIndex], 1.6,
                     LandmarkNamingMetadata{.isHighestSummit = (index == 0U)});
        }
        for (const std::uint32_t columnIndex :
             detail::selectSeparatedColumns(grid, std::move(basinCandidates), 8U, separationCosine)) {
            addEntry(PointOfInterestCategory::Basin, columnIndex,
                     std::format("{:+.0f} m", columns->elevationMeters[columnIndex]),
                     columns->elevationMeters[columnIndex], 1.3, LandmarkNamingMetadata{.isRiftBasin = true});
        }
    }

    assignDeterministicLandmarkNames(catalog.pointsOfInterest, namingMetadata, planetSeed);
    return catalog;
}

} // namespace derivean::engine::planetPointOfInterest
