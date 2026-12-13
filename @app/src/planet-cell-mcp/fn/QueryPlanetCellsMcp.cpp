#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"

#include "planet-cell-mcp/fn/PlanetCellMcpReadings.hpp"
#include "planet-cell-mcp/fn/PlanetCellQueryFieldOperations.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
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
    const auto& state = context.planet;
    if (const char* error = validatePlanetCellMcpReadings(state)) {
        return {{}, std::string(error)};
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
    const auto solarEnergyIntervalSeconds = readSolarEnergyIntervalSeconds(state);
    if (request.field == PlanetCellQueryField::IncidentSolarEnergyJoulesPerSquareMeter && !solarEnergyIntervalSeconds) {
        return {{}, std::string("Solar energy unavailable. Advance by at most one mean solar day and wait for ready.")};
    }
    const auto descriptor =
        std::ranges::find(planetCellQueryFieldDescriptors, request.field, &PlanetCellQueryFieldDescriptor::field);
    if (descriptor == planetCellQueryFieldDescriptors.end()) {
        return {{}, std::string("Unsupported cell query field.")};
    }
    const render::world::PlanetSurfaceMapLayer* layer = nullptr;
    if (descriptor->depthLayer) {
        layer = confirmedDepthLayer(context, *descriptor->depthLayer);
        if (!layer) {
            return {{}, std::string("Material field unavailable at the selected depth.")};
        }
    }
    std::vector<MatchedPlanetCellSample> matchedSamples;
    matchedSamples.reserve(grid.totalCellCount);
    double matchingAreaSquareMeters = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
        double fieldValue = 0.0;
        switch (request.field) {
        case PlanetCellQueryField::SurfaceDisplacementMeters:
            fieldValue = world::surfaceDisplacementMeters(*state.materials->inventory, cellIndex);
            break;
        case PlanetCellQueryField::AreaSquareMeters:
            fieldValue = areaSquareMeters;
            break;
        case PlanetCellQueryField::IncidentSolarIrradianceWattsPerSquareMeter:
            fieldValue = state.incidentSolarIrradianceWattsPerSquareMeter[cellIndex];
            break;
        case PlanetCellQueryField::IncidentSolarEnergyJoulesPerSquareMeter:
            fieldValue = state.incidentSolarEnergy->joulesPerSquareMeter[cellIndex];
            break;
        case PlanetCellQueryField::ContactTemperatureKelvin:
            fieldValue = state.materials->atmosphere.columns[cellIndex].contactTemperatureKelvin;
            break;
        case PlanetCellQueryField::SilicateVaporKilogramsPerSquareMeter:
            fieldValue = simulation::planet::silicateVaporKilogramsPerSquareMeter(
                state.materials->atmosphere.columns[cellIndex], areaSquareMeters);
            break;
        case PlanetCellQueryField::SilicateMassKilograms:
            fieldValue = state.materials->magmaOcean.cells[cellIndex].silicateMassKilograms;
            break;
        case PlanetCellQueryField::InternalEnergyJoules:
            fieldValue = state.materials->magmaOcean.cells[cellIndex].internalEnergyJoules;
            break;
        case PlanetCellQueryField::PotentialTemperatureKelvin:
            fieldValue = state.materials->magmaOcean.cells[cellIndex].potentialTemperatureKelvin;
            break;
        case PlanetCellQueryField::MeltFraction:
            fieldValue = state.materials->magmaOcean.cells[cellIndex].meltFraction;
            break;
        case PlanetCellQueryField::UpperLayerBuoyancyMetersPerSecondSquared:
            fieldValue = state.materials->magmaOcean.cells[cellIndex].upperLayerBuoyancyMetersPerSecondSquared;
            break;
        default:
            if (!layer) {
                return {{}, std::string("Missing depth layer for material field.")};
            }
            fieldValue = layer->values[cellIndex];
            break;
        }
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

        if (request.field == PlanetCellQueryField::PotentialTemperatureKelvin) {
            double totalMass = 0., weightedTemperature = 0.;
            for (const auto& sample : matchedSamples) {
                const double mass = state.materials->magmaOcean.cells[sample.cellIndex].silicateMassKilograms;
                totalMass += mass;
                weightedTemperature += mass * (sample.value - minimumMatchedValue);
            }
            if (!(totalMass > 0.)) {
                return {{}, std::string("Missing silicate mass for temperature average.")};
            }
            statistics["massWeightedMean"] = minimumMatchedValue + weightedTemperature / totalMass;
        }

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
                auto cell = buildPlanetCellMcpReadings(state, sample.cellIndex);
                if (layer) {
                    cell[std::string(descriptor->name)] = sample.value;
                }
                cell["value"] = sample.value;
                selectedCells.push_back(std::move(cell));
            }
        }
    }

    nlohmann::json payload{
        {"worldRunIdentifier", context.worldRunIdentifier},
        {"snapshotRevision", context.snapshotRevision},
        {"seed", std::to_string(state.configuration.seed)},
        {"observedAtSeconds", simulation::time::toApproximateTotalSeconds(state.clock)},
        {"observedClock",
         {
             {"epochSeconds", state.clock.epochSeconds},
             {"localSeconds", state.clock.localSeconds},
         }},
        {"field", std::string(descriptor->name)},
        {"unit", std::string(descriptor->unit)},
        {"solarEnergyIntervalSeconds", solarEnergyIntervalSeconds},
        {"order", std::string(planetCellQueryOrderName(request.order))},
        {"totalCellCount", grid.totalCellCount},
        {"matchingCellCount", matchedSamples.size()},
        {"matchingAreaSquareMeters", matchingAreaSquareMeters},
        {"matchingAreaFraction", matchingAreaFraction},
        {"statistics", std::move(statistics)},
        {"cells", std::move(selectedCells)},
    };
    if (layer) {
        payload["depthMeters"] = context.depthMeters;
    }
    return {std::move(payload), std::nullopt};
}

} // namespace derivean::application
