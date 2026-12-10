#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdint>
#include <string>
#include <utility>

namespace derivean::application {

McpToolCallOutcome readPlanetCellMcp(const PlanetCellMcpContext& context, const PlanetCellLookupRequest& lookup) {
    const auto& state = context.secularThermalState;
    if (state.grid == nullptr || state.grid->totalCellCount == 0U ||
        state.cells.size() != static_cast<std::size_t>(state.grid->totalCellCount)) {
        return {{}, std::string("Secular thermal planet grid is not available.")};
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
            return {{}, std::string("cellIndex is out of range for the active secular planet grid.")};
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

    const auto& cell = state.cells[resolvedCellIndex];
    const auto& cellDirection = grid.cellDirections[resolvedCellIndex];
    auto cellCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(cellDirection);
    const std::uint8_t polygonSideCount = grid.cellPolygonVertexCounts[resolvedCellIndex];
    const double insolationWeightFactor = resolvedCellIndex < state.cellInsolationWeightFactors.size()
                                              ? state.cellInsolationWeightFactors[resolvedCellIndex]
                                              : 0.0;

    simulation::math::Vector3Double eastTangent{};
    simulation::math::Vector3Double northTangent{};
    if (std::hypot(cellDirection.coordinateX, cellDirection.coordinateZ) > 0.0) {
        simulation::sphere::computeGeographicEastNorthTangents(cellDirection, eastTangent, northTangent);
    } else {
        // Canonicalize exact poles (including signed -0.0 horizontal components) to prime meridian 0 deg (East = -Z).
        cellCoordinates.longitudeDegrees = 0.0;
        eastTangent = {0.0, 0.0, -1.0};
        northTangent =
            simulation::math::normalizeVector(simulation::math::computeCrossProduct(cellDirection, eastTangent));
    }
    const double mantleEastVelocityMetersPerSecond =
        simulation::math::computeDotProduct(cell.mantleHorizontalVelocityMetersPerSecond, eastTangent);
    const double mantleNorthVelocityMetersPerSecond =
        simulation::math::computeDotProduct(cell.mantleHorizontalVelocityMetersPerSecond, northTangent);

    auto neighbors = nlohmann::json::array();
    for (std::uint8_t slot = 0U; slot < polygonSideCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[resolvedCellIndex][slot];
        const std::int8_t incidentEdgeSign = grid.cellIncidentEdgeSigns[resolvedCellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborCellIndex = incidentEdgeSign > 0 ? edge.secondCellIndex : edge.firstCellIndex;
        const auto& neighborCell = state.cells[neighborCellIndex];
        const auto neighborCoordinates =
            simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[neighborCellIndex]);

        const auto& firstEdgeCell = state.cells[edge.firstCellIndex];
        const auto& secondEdgeCell = state.cells[edge.secondCellIndex];
        const double inverseCenterDistancePerMeter =
            edge.centerDistanceMeters > 0.0 ? 1.0 / edge.centerDistanceMeters : 0.0;
        const double edgeVelocityFromFirstMetersPerSecond =
            simulation::secularThermal::computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
                firstEdgeCell.mantleConvectionPotentialPascals, secondEdgeCell.mantleConvectionPotentialPascals,
                firstEdgeCell.mantleDynamicViscosityPascalSeconds, secondEdgeCell.mantleDynamicViscosityPascalSeconds,
                inverseCenterDistancePerMeter);
        const double outwardNormalVelocityMetersPerSecond =
            static_cast<double>(incidentEdgeSign) * edgeVelocityFromFirstMetersPerSecond;

        neighbors.push_back({
            {"cellIndex", neighborCellIndex},
            {"edgeIndex", edgeIndex},
            {"edgeLengthMeters", edge.edgeLengthMeters},
            {"centerDistanceMeters", edge.centerDistanceMeters},
            {"latitudeDegrees", neighborCoordinates.latitudeDegrees},
            {"longitudeDegrees", neighborCoordinates.longitudeDegrees},
            {"mantlePotentialTemperatureKelvin", neighborCell.mantlePotentialTemperatureKelvin},
            {"mantlePotentialTemperatureDifferenceKelvin",
             neighborCell.mantlePotentialTemperatureKelvin - cell.mantlePotentialTemperatureKelvin},
            {"lowerMantlePotentialTemperatureDifferenceKelvin",
             neighborCell.lowerMantlePotentialTemperatureKelvin - cell.lowerMantlePotentialTemperatureKelvin},
            {"surfaceTemperatureDifferenceKelvin",
             neighborCell.surfaceTemperatureKelvin - cell.surfaceTemperatureKelvin},
            {"geothermalHeatFluxDifferenceWattsPerSquareMeter",
             neighborCell.geothermalHeatFluxWattsPerSquareMeter - cell.geothermalHeatFluxWattsPerSquareMeter},
            {"mantleConvectionPotentialDifferencePascals",
             neighborCell.mantleConvectionPotentialPascals - cell.mantleConvectionPotentialPascals},
            {"outwardNormalVelocityMetersPerSecond", outwardNormalVelocityMetersPerSecond},
        });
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
        {"totalCellCount", grid.totalCellCount},
        {"cellIndex", resolvedCellIndex},
        {"polygonSideCount", polygonSideCount},
        {"latitudeDegrees", cellCoordinates.latitudeDegrees},
        {"longitudeDegrees", cellCoordinates.longitudeDegrees},
        {"unitDirection", {cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ}},
        {"areaSquareMeters", grid.cellAreasSquareMeters[resolvedCellIndex]},
        {"insolationWeightFactor", insolationWeightFactor},
        {"state",
         {
             {"mantlePotentialTemperatureKelvin", cell.mantlePotentialTemperatureKelvin},
             {"lowerMantlePotentialTemperatureKelvin", cell.lowerMantlePotentialTemperatureKelvin},
             {"mantleColumnEnthalpyJoulesPerSquareMeter", cell.mantleColumnEnthalpyJoulesPerSquareMeter},
             {"upperMantleColumnEnthalpyJoulesPerSquareMeter", cell.upperMantleColumnEnthalpyJoulesPerSquareMeter},
             {"lowerMantleColumnEnthalpyJoulesPerSquareMeter", cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter},
             {"surfaceTemperatureKelvin", cell.surfaceTemperatureKelvin},
             {"mantleMeltFraction", cell.mantleMeltFraction},
             {"geothermalHeatFluxWattsPerSquareMeter", cell.geothermalHeatFluxWattsPerSquareMeter},
             {"coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter",
              cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter},
             {"absorbedSolarFluxWattsPerSquareMeter", cell.absorbedSolarFluxWattsPerSquareMeter},
             {"outgoingLongwaveFluxWattsPerSquareMeter", cell.outgoingLongwaveFluxWattsPerSquareMeter},
             {"thermalLithosphereThicknessMeters", cell.thermalLithosphereThicknessMeters},
             {"mantleDynamicViscosityPascalSeconds", cell.mantleDynamicViscosityPascalSeconds},
             {"mantleConvectionPotentialPascals", cell.mantleConvectionPotentialPascals},
             {"mantleHorizontalVelocityMetersPerSecond",
              {
                  cell.mantleHorizontalVelocityMetersPerSecond.coordinateX,
                  cell.mantleHorizontalVelocityMetersPerSecond.coordinateY,
                  cell.mantleHorizontalVelocityMetersPerSecond.coordinateZ,
              }},
             {"mantleHorizontalSpeedMetersPerSecond", cell.mantleHorizontalSpeedMetersPerSecond},
             {"mantleEastVelocityMetersPerSecond", mantleEastVelocityMetersPerSecond},
             {"mantleNorthVelocityMetersPerSecond", mantleNorthVelocityMetersPerSecond},
             {"mantleUpwellingVelocityMetersPerSecond", cell.mantleUpwellingVelocityMetersPerSecond},
         }},
        {"neighbors", std::move(neighbors)},
    };
    return {std::move(payload), std::nullopt};
}

} // namespace derivean::application
