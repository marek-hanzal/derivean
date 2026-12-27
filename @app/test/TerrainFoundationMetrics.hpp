#pragma once

#include "TerrainFoundationMetricsReport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline double resolveReferenceSeaLevelMeters(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& cells) noexcept {
    if (std::isfinite(cells.processFields.referenceBaseElevationMeters)) {
        return cells.processFields.referenceBaseElevationMeters;
    }
    if (!cells.hasAuthoritativeSurfaceWater || cells.hydrosphere.cellWaterSurfaceElevationMeters.empty()) {
        return 0.0;
    }
    double sum = 0.0;
    double count = 0.0;
    for (std::size_t index = 0U; index < cells.hydrosphere.cellWaterDepthMeters.size(); ++index) {
        if (cells.hydrosphere.cellWaterDepthMeters[index] > 200.0F) {
            sum += cells.hydrosphere.cellWaterSurfaceElevationMeters[index];
            count += 1.0;
        }
    }
    return count > 0.0 ? (sum / count) : 0.0;
}

[[nodiscard]] inline FoundationEpochMetrics measureFoundationEpochMetrics(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::PlanetarySurfaceRelief& cells,
    const glm::dvec3& sunDirectionUnit) {
    FoundationEpochMetrics metrics{};
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || !cells.grid || columns->columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns->grid;
    const auto& process = cells.processFields;
    const std::uint32_t cellCount = columns->columnCount();
    metrics.subdivisionLevel = columns->parameters.subdivisionLevel;
    metrics.cellCount = cellCount;
    const double seaLevelMeters = resolveReferenceSeaLevelMeters(cells);

    std::vector<std::uint8_t> isDryLand(cellCount, 0U);
    double totalArea = 0.0, dryLandArea = 0.0, oceanArea = 0.0, shelfArea = 0.0;
    double lowlandArea = 0.0, uplandArea = 0.0, mountainTwoArea = 0.0, mountainFourArea = 0.0;
    std::vector<double> landElevations;
    landElevations.reserve(cellCount / 2U);
    metrics.minimumOceanElevationMeters = 1.0e9;
    metrics.maximumLandElevationMeters = -1.0e9;

    std::size_t maficPlanetCount = 0U, maficLandCount = 0U, felsicLandCount = 0U;
    const bool hasPrecipitation =
        process.valid && process.drainage.grossPrecipitationMetersPerSecond.size() == cellCount;
    const std::array<double, 4U> bandCenters{{0.0, 30.0, 45.0, 60.0}};
    std::array<std::vector<double>, 4U> bandTemperatures{}, bandPrecipitations{};
    std::array<std::uint32_t, 5U> bestSiteCell{{cellCount, cellCount, cellCount, cellCount, cellCount}};
    std::array<double, 5U> bestSiteScore{{-1.0e12, -1.0e12, -1.0e12, -1.0e12, -1.0e12}};
    const auto computeDaylightBonus = [&](const auto& rawDirection) noexcept {
        const double sunCosine = glm::dot(
            glm::dvec3{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ}, sunDirectionUnit);
        return (sunCosine >= 0.30 && sunCosine <= 0.90) ? 10'000.0 : 0.0;
    };

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        totalArea += area;
        const double waterDepth = cells.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(cells.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        const double relativeElevation = columns->elevationMeters[cellIndex] - seaLevelMeters;
        const double absoluteCellLatitude = std::abs(
            simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[cellIndex]).latitudeDegrees);
        if (absoluteCellLatitude >= 35.0 &&
            columns->surfaceTemperatureKelvin[cellIndex] > metrics.midLatitudePeakTemperatureKelvin) {
            metrics.midLatitudePeakTemperatureKelvin = columns->surfaceTemperatureKelvin[cellIndex];
            metrics.midLatitudePeakCrustTemperatureKelvin = columns->crustTemperatureKelvin[cellIndex];
            metrics.midLatitudePeakBasaltMeters = columns->basaltThicknessMeters[cellIndex];
            metrics.midLatitudePeakElevationMeters = relativeElevation;
        }
        const bool dry = waterDepth <= 0.05 && (!cells.hasAuthoritativeSurfaceWater || relativeElevation >= -0.5);
        isDryLand[cellIndex] = dry ? 1U : 0U;
        const double maficMeters = columns->maficVolcanicEdificeThicknessMeters[cellIndex];
        const double felsicMeters = columns->felsicVolcanicEdificeThicknessMeters[cellIndex];
        metrics.maximumMaficEdificeThicknessMeters = std::max(metrics.maximumMaficEdificeThicknessMeters, maficMeters);
        metrics.maximumFelsicEdificeThicknessMeters =
            std::max(metrics.maximumFelsicEdificeThicknessMeters, felsicMeters);
        maficPlanetCount += (maficMeters > 120.0) ? 1U : 0U;
        if (!dry) {
            metrics.minimumOceanElevationMeters = std::min(metrics.minimumOceanElevationMeters, relativeElevation);
            (relativeElevation >= -200.0 ? shelfArea : oceanArea) += area;
            continue;
        }
        ++metrics.dryLandCellCount;
        dryLandArea += area;
        landElevations.push_back(relativeElevation);
        metrics.maximumLandElevationMeters = std::max(metrics.maximumLandElevationMeters, relativeElevation);
        if (relativeElevation < 1'000.0) {
            lowlandArea += area;
        } else if (relativeElevation < 2'000.0) {
            uplandArea += area;
        } else {
            mountainTwoArea += area;
            mountainFourArea += (relativeElevation >= 4'000.0) ? area : 0.0;
        }
        maficLandCount += (maficMeters > 120.0) ? 1U : 0U;
        felsicLandCount += (felsicMeters > 150.0) ? 1U : 0U;
        const auto& rawDirection = grid.cellDirections[cellIndex];
        const double daylightBonus = computeDaylightBonus(rawDirection);
        const double absoluteLatitude =
            std::abs(simulation::sphere::computeGeographicCoordinatesDegrees(rawDirection).latitudeDegrees);
        const double precipitationMillimetersPerYear =
            hasPrecipitation ? static_cast<double>(process.drainage.grossPrecipitationMetersPerSecond[cellIndex]) *
                                   simulation::chronology::secondsPerJulianYear * 1000.0
                             : 0.0;
        for (std::size_t bandIndex = 0U; bandIndex < bandCenters.size(); ++bandIndex) {
            if (std::abs(absoluteLatitude - bandCenters[bandIndex]) <= 5.0) {
                bandTemperatures[bandIndex].push_back(columns->surfaceTemperatureKelvin[cellIndex]);
                bandPrecipitations[bandIndex].push_back(precipitationMillimetersPerYear);
            }
        }
        const auto consider = [&](std::size_t slot, double score) {
            if (score > bestSiteScore[slot]) {
                bestSiteScore[slot] = score;
                bestSiteCell[slot] = cellIndex;
            }
        };
        consider(0U, daylightBonus + relativeElevation);
        if (relativeElevation > 150.0 && relativeElevation < 1'200.0 && absoluteLatitude < 55.0) {
            consider(1U, daylightBonus + 1000.0 - std::abs(relativeElevation - 450.0) - absoluteLatitude * 4.0);
        }
        if (absoluteLatitude < 65.0) {
            consider(3U,
                     daylightBonus + maficMeters + felsicMeters * 1.5 +
                         static_cast<double>(columns->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex]) *
                             50.0);
        }
    }

    double coastPerimeterMeters = 0.0;
    for (const auto& edge : grid.edges) {
        if (edge.firstCellIndex < cellCount && edge.secondCellIndex < cellCount &&
            isDryLand[edge.firstCellIndex] != isDryLand[edge.secondCellIndex]) {
            coastPerimeterMeters += edge.edgeLengthMeters;
            const std::uint32_t landCell =
                isDryLand[edge.firstCellIndex] != 0U ? edge.firstCellIndex : edge.secondCellIndex;
            const auto& rawDirection = grid.cellDirections[landCell];
            const double score =
                computeDaylightBonus(rawDirection) +
                std::min(columns->elevationMeters[landCell] - seaLevelMeters, 1'500.0) -
                std::abs(simulation::sphere::computeGeographicCoordinatesDegrees(rawDirection).latitudeDegrees) * 6.0;
            if (score > bestSiteScore[2]) {
                bestSiteScore[2] = score;
                bestSiteCell[2] = landCell;
            }
        }
    }
    const bool hasRunoffDischarge =
        process.valid && process.drainage.runoffDischargeCubicMetersPerSecond.size() == cellCount;
    const bool hasTopographicReliefSlope = process.valid && process.cellTopographicReliefSlope.size() == cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isDryLand[cellIndex] == 0U || cellIndex == bestSiteCell[0] || cellIndex == bestSiteCell[1] ||
            cellIndex == bestSiteCell[2] || cellIndex == bestSiteCell[3]) {
            continue;
        }
        const double relativeElevation = columns->elevationMeters[cellIndex] - seaLevelMeters;
        const auto& rawDirection = grid.cellDirections[cellIndex];
        const double absoluteLatitude =
            std::abs(simulation::sphere::computeGeographicCoordinatesDegrees(rawDirection).latitudeDegrees);
        if (relativeElevation <= 180.0 || relativeElevation >= 2'600.0 || absoluteLatitude >= 60.0) {
            continue;
        }
        const double runoffDischarge =
            hasRunoffDischarge
                ? std::max(0.0, static_cast<double>(process.drainage.runoffDischargeCubicMetersPerSecond[cellIndex]))
                : 0.0;
        const double topographicReliefSlope =
            hasTopographicReliefSlope
                ? std::max(0.0, static_cast<double>(process.cellTopographicReliefSlope[cellIndex]))
                : 0.0;
        const double score = computeDaylightBonus(rawDirection) + std::log1p(runoffDischarge) * 180.0 +
                             std::min(topographicReliefSlope, 0.08) * 6000.0;
        if (score > bestSiteScore[4]) {
            bestSiteScore[4] = score;
            bestSiteCell[4] = cellIndex;
        }
    }
    measureLandConnectivity(grid, isDryLand, totalArea, dryLandArea, metrics);
    if (dryLandArea > 0.0) {
        metrics.coastlineIrregularityIndex = coastPerimeterMeters / (2.0 * std::sqrt(std::numbers::pi * dryLandArea));
    }
    if (totalArea > 0.0) {
        metrics.dryLandAreaFraction = dryLandArea / totalArea;
        metrics.oceanFraction = oceanArea / totalArea;
        metrics.shelfFraction = shelfArea / totalArea;
        metrics.lowlandFraction = lowlandArea / totalArea;
        metrics.uplandFraction = uplandArea / totalArea;
        metrics.mountainOverTwoKilometersFraction = mountainTwoArea / totalArea;
        metrics.mountainOverFourKilometersFraction = mountainFourArea / totalArea;
    }
    std::ranges::sort(landElevations);
    metrics.landElevationMedianMeters = computeSortedPercentile(landElevations, 0.50);
    metrics.landElevationPercentile95Meters = computeSortedPercentile(landElevations, 0.95);
    metrics.maficVolcanicCoveragePlanetFraction =
        static_cast<double>(maficPlanetCount) / static_cast<double>(cellCount);
    if (metrics.dryLandCellCount > 0U) {
        metrics.maficVolcanicCoverageLandFraction =
            static_cast<double>(maficLandCount) / static_cast<double>(metrics.dryLandCellCount);
        metrics.felsicVolcanicCoverageLandFraction =
            static_cast<double>(felsicLandCount) / static_cast<double>(metrics.dryLandCellCount);
    }
    populateCraterAndClimateSummary(*columns, isDryLand, bandCenters, bandTemperatures, bandPrecipitations, metrics);
    const std::array<const char*, 5U> siteIdentifiers{
        {"01_mountain", "02_interior", "03_coast", "04_volcanic_crater", "05_canyon_valley"}};
    for (std::size_t slot = 0U; slot < 5U; ++slot) {
        auto& site = metrics.contourSites[slot];
        site.identifier = siteIdentifiers[slot];
        if (bestSiteCell[slot] < cellCount) {
            const auto& direction = grid.cellDirections[bestSiteCell[slot]];
            const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(direction);
            site.latitudeDegrees = geographic.latitudeDegrees;
            site.longitudeDegrees = geographic.longitudeDegrees;
            site.elevationMeters = columns->elevationMeters[bestSiteCell[slot]] - seaLevelMeters;
            site.directionUnit = {direction.coordinateX, direction.coordinateY, direction.coordinateZ};
            site.found = true;
        }
    }
    return metrics;
}

} // namespace derivean::application::test
