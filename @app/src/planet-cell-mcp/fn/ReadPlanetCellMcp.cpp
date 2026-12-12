#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-cell-mcp/fn/BuildPlanetColumnReadings.hpp"
#include "planet-cell-mcp/fn/PlanetCellMcpReadings.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdint>
#include <string>
#include <utility>

namespace derivean::application {

McpToolCallOutcome readPlanetCellMcp(const PlanetCellMcpContext& context, const PlanetCellLookupRequest& lookup) {
    const auto& state = context.planet;
    if (const char* error = validatePlanetCellMcpReadings(state)) {
        return {{}, std::string(error)};
    }
    const auto& grid = *state.grid;
    const bool hasCellIndex = lookup.cellIndex.has_value();
    const bool hasLatitude = lookup.latitudeDegrees.has_value();
    const bool hasLongitude = lookup.longitudeDegrees.has_value();
    if (hasCellIndex == (hasLatitude || hasLongitude) || hasLatitude != hasLongitude) {
        return {{}, std::string("Provide either cellIndex or both latitudeDegrees and longitudeDegrees.")};
    }

    std::uint32_t resolvedCellIndex = 0U;
    if (hasCellIndex) {
        if (*lookup.cellIndex >= grid.totalCellCount) {
            return {{}, std::string("cellIndex is out of range for the active planet grid.")};
        }
        resolvedCellIndex = *lookup.cellIndex;
    } else {
        const double latitudeDegrees = *lookup.latitudeDegrees;
        const double longitudeDegrees = *lookup.longitudeDegrees;
        if (!std::isfinite(latitudeDegrees) || latitudeDegrees < -90.0 || latitudeDegrees > 90.0 ||
            !std::isfinite(longitudeDegrees) || longitudeDegrees < -180.0 || longitudeDegrees > 180.0) {
            return {{}, std::string("latitudeDegrees must be in [-90, 90] and longitudeDegrees in [-180, 180].")};
        }
        const auto queryDirection =
            simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
        resolvedCellIndex = simulation::sphere::locateVoronoiCell(grid, queryDirection);
    }

    const auto& cellDirection = grid.cellDirections[resolvedCellIndex];
    const std::uint8_t polygonSideCount = grid.cellPolygonVertexCounts[resolvedCellIndex];
    auto neighbors = nlohmann::json::array();
    for (std::size_t side = 0; side < polygonSideCount; ++side) {
        const auto edgeIndex = grid.cellIncidentEdgeIndices[resolvedCellIndex][side];
        const auto& edge = grid.edges[edgeIndex];
        const auto neighbor = edge.firstCellIndex == resolvedCellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        auto readings = buildPlanetCellMcpReadings(state, neighbor);
        readings["edgeIndex"] = edgeIndex;
        readings["edgeLengthMeters"] = edge.edgeLengthMeters;
        readings["centerDistanceMeters"] = edge.centerDistanceMeters;
        neighbors.push_back(std::move(readings));
    }
    auto payload = buildPlanetCellMcpReadings(state, resolvedCellIndex);
    if (const char* error = appendPlanetColumnReadings(payload, state, resolvedCellIndex)) {
        return {{}, std::string(error)};
    }
    payload["worldRunIdentifier"] = context.worldRunIdentifier;
    payload["snapshotRevision"] = context.snapshotRevision;
    payload["seed"] = std::to_string(state.configuration.seed);
    payload["observedAtSeconds"] = simulation::time::toApproximateTotalSeconds(state.clock);
    payload["observedClock"] = {{"epochSeconds", state.clock.epochSeconds}, {"localSeconds", state.clock.localSeconds}};
    payload["totalCellCount"] = grid.totalCellCount;
    payload["unitDirection"] = {cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
    payload["solarEnergyIntervalSeconds"] = readSolarEnergyIntervalSeconds(state);
    payload["polygonSideCount"] = polygonSideCount;
    payload["neighbors"] = std::move(neighbors);
    return {std::move(payload), std::nullopt};
}

} // namespace derivean::application
