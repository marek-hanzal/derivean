#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>
#include <queue>
#include <vector>

namespace derivean::application::test {

struct FoundationContourSite {
    const char* identifier = "";
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double elevationMeters = 0.0;
    glm::dvec3 directionUnit{0.0, 1.0, 0.0};
    bool found = false;
};

struct FoundationLatitudeBandMetrics {
    double centerLatitudeDegrees = 0.0;
    std::size_t landCellCount = 0U;
    double temperatureStandardDeviationKelvin = 0.0;
    double temperatureSpanKelvin = 0.0;
    double precipitationStandardDeviationMillimetersPerYear = 0.0;
    double precipitationSpanMillimetersPerYear = 0.0;
};

struct FoundationEpochMetrics {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t cellCount = 0U;
    std::size_t dryLandCellCount = 0U;
    double dryLandAreaFraction = 0.0;
    std::size_t landComponentCount = 0U;
    std::size_t majorContinentCount = 0U;
    double largestContinentLandShare = 0.0;
    double coastlineIrregularityIndex = 0.0;
    double oceanFraction = 0.0;
    double shelfFraction = 0.0;
    double lowlandFraction = 0.0;
    double uplandFraction = 0.0;
    double mountainOverTwoKilometersFraction = 0.0;
    double mountainOverFourKilometersFraction = 0.0;
    double landElevationMedianMeters = 0.0;
    double landElevationPercentile95Meters = 0.0;
    double maximumLandElevationMeters = 0.0;
    double minimumOceanElevationMeters = 0.0;
    std::size_t totalMacroCraters = 0U;
    std::size_t activeMacroCraters = 0U;
    std::size_t dryLandMacroCraters = 0U;
    std::size_t cratersOverFiftyMetersRelief = 0U;
    std::size_t cratersOverTwoHundredMetersRelief = 0U;
    double maximumCraterResidualReliefMeters = 0.0;
    double maficVolcanicCoveragePlanetFraction = 0.0;
    double maficVolcanicCoverageLandFraction = 0.0;
    double felsicVolcanicCoverageLandFraction = 0.0;
    double maximumMaficEdificeThicknessMeters = 0.0;
    double maximumFelsicEdificeThicknessMeters = 0.0;
    double midLatitudePeakTemperatureKelvin = 0.0;
    double midLatitudePeakCrustTemperatureKelvin = 0.0;
    double midLatitudePeakBasaltMeters = 0.0;
    double midLatitudePeakElevationMeters = 0.0;
    std::array<FoundationLatitudeBandMetrics, 4U> latitudeBands{};
    std::array<FoundationContourSite, 5U> contourSites{};
};

[[nodiscard]] inline double computeSampleStandardDeviation(const std::vector<double>& values) noexcept {
    if (values.size() < 2U) {
        return 0.0;
    }
    double sum = 0.0;
    for (const double value : values) {
        sum += value;
    }
    const double mean = sum / static_cast<double>(values.size());
    double squaredSum = 0.0;
    for (const double value : values) {
        const double delta = value - mean;
        squaredSum += delta * delta;
    }
    return std::sqrt(squaredSum / static_cast<double>(values.size()));
}

[[nodiscard]] inline double computeSortedPercentile(const std::vector<double>& sortedValues, double quantile) noexcept {
    if (sortedValues.empty()) {
        return 0.0;
    }
    const double clamped = std::clamp(quantile, 0.0, 1.0);
    const std::size_t index =
        static_cast<std::size_t>(std::floor(clamped * static_cast<double>(sortedValues.size() - 1U) + 0.5));
    return sortedValues[std::min(index, sortedValues.size() - 1U)];
}

inline void measureLandConnectivity(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                    const std::vector<std::uint8_t>& isDryLand, double totalArea, double dryLandArea,
                                    FoundationEpochMetrics& metrics) {
    const std::uint32_t cellCount = grid.totalCellCount;
    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::vector<double> componentAreas;
    std::queue<std::uint32_t> frontier;
    for (std::uint32_t startCell = 0U; startCell < cellCount; ++startCell) {
        if (isDryLand[startCell] == 0U || visited[startCell] != 0U) {
            continue;
        }
        visited[startCell] = 1U;
        frontier.push(startCell);
        std::size_t componentCells = 0U;
        double componentArea = 0.0;
        while (!frontier.empty()) {
            const std::uint32_t current = frontier.front();
            frontier.pop();
            ++componentCells;
            componentArea += grid.cellAreasSquareMeters[current];
            const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[current], 6U);
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = grid.cellNeighborIndices[current][slot];
                if (neighbor < cellCount && isDryLand[neighbor] != 0U && visited[neighbor] == 0U) {
                    visited[neighbor] = 1U;
                    frontier.push(neighbor);
                }
            }
        }
        if (componentCells >= 3U) {
            componentAreas.push_back(componentArea);
        }
    }
    std::ranges::sort(componentAreas, std::greater<double>{});
    metrics.landComponentCount = componentAreas.size();
    for (const double area : componentAreas) {
        metrics.majorContinentCount += (area >= totalArea * 0.01) ? 1U : 0U;
    }
    if (!componentAreas.empty() && dryLandArea > 0.0) {
        metrics.largestContinentLandShare = componentAreas.front() / dryLandArea;
    }
}

inline void populateCraterAndClimateSummary(const simulation::planetColumns::PlanetColumns& columns,
                                            const std::vector<std::uint8_t>& isDryLand,
                                            const std::array<double, 4U>& bandCenters,
                                            std::array<std::vector<double>, 4U>& bandTemperatures,
                                            std::array<std::vector<double>, 4U>& bandPrecipitations,
                                            FoundationEpochMetrics& metrics) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto& craters = columns.impactCraters.macroCraters;
    metrics.totalMacroCraters = craters.size();
    for (std::size_t craterIndex = 0U; craterIndex < craters.size(); ++craterIndex) {
        const auto& crater = craters[craterIndex];
        const double residualRim =
            std::max(0.0, static_cast<double>(crater.rimHeightMeters) *
                                  std::max(0.0, 1.0 - static_cast<double>(crater.degradationFraction)) -
                              static_cast<double>(crater.burialFillMeters) * 0.25);
        metrics.activeMacroCraters += (crater.degradationFraction < 0.95F) ? 1U : 0U;
        metrics.dryLandMacroCraters +=
            (crater.hostCellIndex < cellCount && isDryLand[crater.hostCellIndex] != 0U) ? 1U : 0U;
        metrics.cratersOverFiftyMetersRelief += (residualRim > 50.0) ? 1U : 0U;
        metrics.cratersOverTwoHundredMetersRelief += (residualRim > 200.0) ? 1U : 0U;
        metrics.maximumCraterResidualReliefMeters = std::max(metrics.maximumCraterResidualReliefMeters, residualRim);
    }
    for (std::size_t bandIndex = 0U; bandIndex < bandCenters.size(); ++bandIndex) {
        auto& band = metrics.latitudeBands[bandIndex];
        band.centerLatitudeDegrees = bandCenters[bandIndex];
        band.landCellCount = bandTemperatures[bandIndex].size();
        std::ranges::sort(bandTemperatures[bandIndex]);
        std::ranges::sort(bandPrecipitations[bandIndex]);
        band.temperatureStandardDeviationKelvin = computeSampleStandardDeviation(bandTemperatures[bandIndex]);
        band.temperatureSpanKelvin = computeSortedPercentile(bandTemperatures[bandIndex], 0.95) -
                                     computeSortedPercentile(bandTemperatures[bandIndex], 0.05);
        band.precipitationStandardDeviationMillimetersPerYear =
            computeSampleStandardDeviation(bandPrecipitations[bandIndex]);
        band.precipitationSpanMillimetersPerYear = computeSortedPercentile(bandPrecipitations[bandIndex], 0.95) -
                                                   computeSortedPercentile(bandPrecipitations[bandIndex], 0.05);
    }
}

inline void printFoundationEpochMetrics(std::FILE* stream, const char* epochLabel, double evolveSeconds,
                                        const FoundationEpochMetrics& metrics) {
    std::fprintf(stream, "\n=== Foundation Metrics [%s] (L%u, cells=%u, evolve=%.2fs) ===\n", epochLabel,
                 metrics.subdivisionLevel, metrics.cellCount, evolveSeconds);
    std::fprintf(stream,
                 "Continents: dryLand=%.1f%% (%zu cells) components=%zu major(>=1%%)=%zu largestShare=%.1f%% "
                 "coastIrregularity=%.2f\n",
                 metrics.dryLandAreaFraction * 100.0, metrics.dryLandCellCount, metrics.landComponentCount,
                 metrics.majorContinentCount, metrics.largestContinentLandShare * 100.0,
                 metrics.coastlineIrregularityIndex);
    std::fprintf(stream,
                 "Hypsometry: ocean(<-200m)=%.1f%% shelf=%.1f%% lowland(0-1km)=%.1f%% upland(1-2km)=%.1f%% "
                 "mtn(>2km)=%.2f%% highMtn(>4km)=%.2f%% | landMed=%.0fm p95=%.0fm max=%.0fm oceanMin=%.0fm\n",
                 metrics.oceanFraction * 100.0, metrics.shelfFraction * 100.0, metrics.lowlandFraction * 100.0,
                 metrics.uplandFraction * 100.0, metrics.mountainOverTwoKilometersFraction * 100.0,
                 metrics.mountainOverFourKilometersFraction * 100.0, metrics.landElevationMedianMeters,
                 metrics.landElevationPercentile95Meters, metrics.maximumLandElevationMeters,
                 metrics.minimumOceanElevationMeters);
    std::fprintf(stream, "Craters: total=%zu active(<0.95deg)=%zu onLand=%zu rim>50m=%zu rim>200m=%zu maxRim=%.1fm\n",
                 metrics.totalMacroCraters, metrics.activeMacroCraters, metrics.dryLandMacroCraters,
                 metrics.cratersOverFiftyMetersRelief, metrics.cratersOverTwoHundredMetersRelief,
                 metrics.maximumCraterResidualReliefMeters);
    std::fprintf(stream,
                 "Volcanism: mafic>120m planet=%.1f%% land=%.1f%% max=%.0fm | felsic>150m land=%.1f%% max=%.0fm\n",
                 metrics.maficVolcanicCoveragePlanetFraction * 100.0, metrics.maficVolcanicCoverageLandFraction * 100.0,
                 metrics.maximumMaficEdificeThicknessMeters, metrics.felsicVolcanicCoverageLandFraction * 100.0,
                 metrics.maximumFelsicEdificeThicknessMeters);
    for (const auto& band : metrics.latitudeBands) {
        std::fprintf(stream,
                     "Climate |lat|=%.0f+-5deg (n=%zu): T_std=%.2f K (p95-p5=%.1f K) | "
                     "P_std=%.1f mm/yr (p95-p5=%.0f mm/yr)\n",
                     band.centerLatitudeDegrees, band.landCellCount, band.temperatureStandardDeviationKelvin,
                     band.temperatureSpanKelvin, band.precipitationStandardDeviationMillimetersPerYear,
                     band.precipitationSpanMillimetersPerYear);
    }
    std::fprintf(stream, "MidLat(|lat|>=35) peak T=%.1f K (Tcrust=%.0f K basalt=%.0fm elev=%.0fm)\n",
                 metrics.midLatitudePeakTemperatureKelvin, metrics.midLatitudePeakCrustTemperatureKelvin,
                 metrics.midLatitudePeakBasaltMeters, metrics.midLatitudePeakElevationMeters);
    std::fflush(stream);
}

} // namespace derivean::application::test
