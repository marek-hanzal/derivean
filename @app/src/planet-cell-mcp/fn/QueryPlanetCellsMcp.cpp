#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"

#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-cell-mcp/fn/PlanetCellQueryFieldOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::application {
namespace {

struct MatchedPlanetCellSample {
    std::uint32_t cellIndex = 0U;
    double value = 0.0;
    double areaSquareMeters = 0.0;
};

[[nodiscard]] bool matchesVerticalFlowFilter(double upwellingVelocityMetersPerSecond,
                                             PlanetCellVerticalFlowFilter filter) noexcept {
    switch (filter) {
    case PlanetCellVerticalFlowFilter::Any:
        return true;
    case PlanetCellVerticalFlowFilter::Upwelling:
        return upwellingVelocityMetersPerSecond > 0.0;
    case PlanetCellVerticalFlowFilter::Downwelling:
        return upwellingVelocityMetersPerSecond < 0.0;
    }
    return true;
}

[[nodiscard]] double selectAreaWeightedPercentile(std::span<const MatchedPlanetCellSample> sortedAscendingSamples,
                                                  double totalMatchingAreaSquareMeters,
                                                  double quantileFraction) noexcept {
    const double targetAreaSquareMeters = quantileFraction * totalMatchingAreaSquareMeters;
    double cumulativeAreaSquareMeters = 0.0;
    for (const auto& sample : sortedAscendingSamples) {
        cumulativeAreaSquareMeters += sample.areaSquareMeters;
        if (cumulativeAreaSquareMeters >= targetAreaSquareMeters) {
            return sample.value;
        }
    }
    return sortedAscendingSamples.back().value;
}

} // namespace

McpToolCallOutcome queryPlanetCellsMcp(const PlanetCellMcpContext& context, const PlanetCellQueryRequest& request) {
    const auto& state = context.secularThermalState;
    if (state.grid == nullptr || state.grid->totalCellCount == 0U ||
        state.cells.size() != static_cast<std::size_t>(state.grid->totalCellCount)) {
        return {{}, std::string("Secular thermal planet grid is not available.")};
    }
    if (request.limit > maximumPlanetCellQueryLimit) {
        return {{}, std::string("limit exceeds the maximum supported cell count.")};
    }
    if ((request.minimumValue && !std::isfinite(*request.minimumValue)) ||
        (request.maximumValue && !std::isfinite(*request.maximumValue))) {
        return {{}, std::string("minimumValue and maximumValue must be finite.")};
    }
    if (request.minimumValue && request.maximumValue && *request.minimumValue > *request.maximumValue) {
        return {{}, std::string("minimumValue must not exceed maximumValue.")};
    }

    const auto& grid = *state.grid;
    const bool hasTectonicCells = state.tectonicPlates.cells.size() == static_cast<std::size_t>(grid.totalCellCount);
    const bool hasCrustCells = state.crust.cells.size() == static_cast<std::size_t>(grid.totalCellCount);
    const bool hasIsostasyCells = state.isostasy.cells.size() == static_cast<std::size_t>(grid.totalCellCount);
    std::vector<MatchedPlanetCellSample> matchedSamples;
    matchedSamples.reserve(grid.totalCellCount);
    double matchingAreaSquareMeters = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        if (!matchesVerticalFlowFilter(cell.mantleUpwellingVelocityMetersPerSecond, request.verticalFlowFilter)) {
            continue;
        }
        const auto* plateCell = hasTectonicCells ? &state.tectonicPlates.cells[cellIndex] : nullptr;
        const auto* crustCell = hasCrustCells ? &state.crust.cells[cellIndex] : nullptr;
        const auto* isostasyCell = hasIsostasyCells ? &state.isostasy.cells[cellIndex] : nullptr;
        if (request.field == PlanetCellQueryField::CrustMeanTemperatureKelvin &&
            (crustCell == nullptr || !simulation::crustEvolution::hasSolidCrustTemperatureSample(*crustCell))) {
            continue;
        }
        const double fieldValue = readPlanetCellFieldValue(cell, plateCell, crustCell, isostasyCell, request.field);
        const double areaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
        if (!std::isfinite(fieldValue) || !std::isfinite(areaSquareMeters) || areaSquareMeters <= 0.0) {
            continue;
        }
        if (request.minimumValue && fieldValue < *request.minimumValue) {
            continue;
        }
        if (request.maximumValue && fieldValue > *request.maximumValue) {
            continue;
        }
        matchedSamples.push_back(MatchedPlanetCellSample{cellIndex, fieldValue, areaSquareMeters});
        matchingAreaSquareMeters += areaSquareMeters;
    }

    const double totalAreaSquareMeters = grid.totalSurfaceAreaSquareMeters;
    const double matchingAreaFraction =
        totalAreaSquareMeters > 0.0 ? matchingAreaSquareMeters / totalAreaSquareMeters : 0.0;

    nlohmann::json statistics = nullptr;
    auto selectedCells = nlohmann::json::array();

    if (!matchedSamples.empty() && matchingAreaSquareMeters > 0.0) {
        std::sort(matchedSamples.begin(), matchedSamples.end(),
                  [](const MatchedPlanetCellSample& first, const MatchedPlanetCellSample& second) {
                      if (first.value != second.value) {
                          return first.value < second.value;
                      }
                      return first.cellIndex < second.cellIndex;
                  });

        // Center weighted mean and variance on minimumMatchedValue so singleton, constant, and tightly clustered
        // high-magnitude fields retain full precision without catastrophic cancellation.
        const double minimumMatchedValue = matchedSamples.front().value;
        const double maximumMatchedValue = matchedSamples.back().value;
        double weightedOffsetSum = 0.0;
        for (const auto& sample : matchedSamples) {
            weightedOffsetSum += sample.areaSquareMeters * (sample.value - minimumMatchedValue);
        }
        const double meanOffsetFromMinimum = weightedOffsetSum / matchingAreaSquareMeters;
        const double areaWeightedMean =
            std::clamp(minimumMatchedValue + meanOffsetFromMinimum, minimumMatchedValue, maximumMatchedValue);

        double weightedSquaredDeviationSum = 0.0;
        for (const auto& sample : matchedSamples) {
            const double deviation = (sample.value - minimumMatchedValue) - meanOffsetFromMinimum;
            weightedSquaredDeviationSum += sample.areaSquareMeters * deviation * deviation;
        }
        const double areaWeightedStandardDeviation =
            std::sqrt(std::max(0.0, weightedSquaredDeviationSum / matchingAreaSquareMeters));

        statistics = {
            {"minimum", minimumMatchedValue},
            {"areaWeightedMean", areaWeightedMean},
            {"maximum", maximumMatchedValue},
            {"areaWeightedStandardDeviation", areaWeightedStandardDeviation},
            {"areaWeightedPercentiles",
             {
                 {"percentile05", selectAreaWeightedPercentile(matchedSamples, matchingAreaSquareMeters, 0.05)},
                 {"percentile25", selectAreaWeightedPercentile(matchedSamples, matchingAreaSquareMeters, 0.25)},
                 {"percentile50", selectAreaWeightedPercentile(matchedSamples, matchingAreaSquareMeters, 0.50)},
                 {"percentile75", selectAreaWeightedPercentile(matchedSamples, matchingAreaSquareMeters, 0.75)},
                 {"percentile95", selectAreaWeightedPercentile(matchedSamples, matchingAreaSquareMeters, 0.95)},
             }},
        };

        const std::size_t resultCount = std::min(request.limit, matchedSamples.size());
        if (resultCount > 0U) {
            if (request.order == PlanetCellQueryOrder::Descending) {
                std::partial_sort(matchedSamples.begin(),
                                  matchedSamples.begin() + static_cast<std::ptrdiff_t>(resultCount),
                                  matchedSamples.end(),
                                  [](const MatchedPlanetCellSample& first, const MatchedPlanetCellSample& second) {
                                      if (first.value != second.value) {
                                          return first.value > second.value;
                                      }
                                      return first.cellIndex < second.cellIndex;
                                  });
            }
            for (std::size_t rank = 0U; rank < resultCount; ++rank) {
                const auto& sample = matchedSamples[rank];
                const auto& cell = state.cells[sample.cellIndex];
                const auto coordinates =
                    simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[sample.cellIndex]);
                const simulation::tectonicPlates::TectonicPlateCellState plateCell =
                    hasTectonicCells ? state.tectonicPlates.cells[sample.cellIndex]
                                     : simulation::tectonicPlates::TectonicPlateCellState{};
                const simulation::crustEvolution::CrustCellState crustCell =
                    hasCrustCells ? state.crust.cells[sample.cellIndex] : simulation::crustEvolution::CrustCellState{};
                const simulation::planetaryIsostasy::PlanetaryIsostasyCellState isostasyCell =
                    hasIsostasyCells ? state.isostasy.cells[sample.cellIndex]
                                     : simulation::planetaryIsostasy::PlanetaryIsostasyCellState{};
                selectedCells.push_back({
                    {"cellIndex", sample.cellIndex},
                    {"value", sample.value},
                    {"latitudeDegrees", coordinates.latitudeDegrees},
                    {"longitudeDegrees", coordinates.longitudeDegrees},
                    {"areaSquareMeters", sample.areaSquareMeters},
                    {"mantlePotentialTemperatureKelvin", cell.mantlePotentialTemperatureKelvin},
                    {"surfaceTemperatureKelvin", cell.surfaceTemperatureKelvin},
                    {"geothermalHeatFluxWattsPerSquareMeter", cell.geothermalHeatFluxWattsPerSquareMeter},
                    {"mantleHorizontalSpeedMetersPerSecond", cell.mantleHorizontalSpeedMetersPerSecond},
                    {"mantleUpwellingVelocityMetersPerSecond", cell.mantleUpwellingVelocityMetersPerSecond},
                    {"plateIdentifier", plateCell.plateIdentifier},
                    {"plateSpeedMetersPerSecond", plateCell.plateSpeedMetersPerSecond},
                    {"lithosphereStressPascals", plateCell.lithosphereStressPascals},
                    {"lithosphereDamage", plateCell.lithosphereDamage},
                    {"crustThicknessMeters", crustCell.crustThicknessMeters},
                    {"continentalCrustFraction", crustCell.continentalCrustFraction},
                    {"lithosphereAgeSeconds", crustCell.lithosphereAgeSeconds},
                    {"crustMeanTemperatureKelvin", crustCell.crustMeanTemperatureKelvin},
                    {"crustRadiogenicHeatFluxWattsPerSquareMeter",
                     crustCell.crustRadiogenicHeatFluxWattsPerSquareMeter},
                    {"mantleToCrustHeatFluxWattsPerSquareMeter", cell.mantleToCrustHeatFluxWattsPerSquareMeter},
                    {"surfaceElevationMeters", isostasyCell.surfaceElevationMeters},
                    {"mohoDepthMeters", isostasyCell.mohoDepthMeters},
                });
            }
        }
    }

    nlohmann::json payload{
        {"worldRunIdentifier", context.worldRunIdentifier},
        {"snapshotRevision", context.snapshotRevision},
        {"impactSeed", std::to_string(context.impactSeed)},
        {"observedAtSeconds", simulation::time::toApproximateTotalSeconds(context.observedClock)},
        {"observedClock",
         {
             {"epochSeconds", context.observedClock.epochSeconds},
             {"localSeconds", context.observedClock.localSeconds},
         }},
        {"field", std::string(planetCellQueryFieldName(request.field))},
        {"unit", std::string(planetCellQueryFieldUnit(request.field))},
        {"order", std::string(planetCellQueryOrderName(request.order))},
        {"verticalFlow", std::string(planetCellVerticalFlowFilterName(request.verticalFlowFilter))},
        {"totalCellCount", grid.totalCellCount},
        {"matchingCellCount", matchedSamples.size()},
        {"matchingAreaSquareMeters", matchingAreaSquareMeters},
        {"matchingAreaFraction", matchingAreaFraction},
        {"statistics", std::move(statistics)},
        {"cells", std::move(selectedCells)},
    };
    return {std::move(payload), std::nullopt};
}

} // namespace derivean::application
