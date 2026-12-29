#pragma once

#include "SimulationTestSupport.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>

namespace derivean::simulation::test::crustalSpreadingFixtures {

struct MarginEdgePair {
    std::uint32_t passiveDenseCell = 0U;
    std::uint32_t activeDenseCell = 0U;
    std::size_t passiveEdgeIndex = 0U;
    std::size_t activeEdgeIndex = 0U;
    bool found = false;
};

[[nodiscard]] inline MarginEdgePair findDistinctMarginEdges(const planetColumns::PlanetColumns& columns) noexcept {
    const auto& grid = *columns.grid;
    MarginEdgePair pair{.passiveDenseCell = columns.columnCount(),
                        .activeDenseCell = columns.columnCount(),
                        .passiveEdgeIndex = columns.edgeCount(),
                        .activeEdgeIndex = columns.edgeCount()};
    for (std::size_t edgeIndex = 0U; edgeIndex < columns.edgeCount(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const bool firstIsBuoyant = columns.felsicThicknessMeters[edge.firstCellIndex] > 15'000.0;
        if (firstIsBuoyant == (columns.felsicThicknessMeters[edge.secondCellIndex] > 15'000.0)) {
            continue;
        }
        const std::uint32_t denseCell = firstIsBuoyant ? edge.secondCellIndex : edge.firstCellIndex;
        if (pair.passiveDenseCell == columns.columnCount()) {
            pair.passiveDenseCell = denseCell;
            pair.passiveEdgeIndex = edgeIndex;
        } else if (denseCell != pair.passiveDenseCell &&
                   core::computeDotProduct(grid.cellDirections[denseCell], grid.cellDirections[pair.passiveDenseCell]) <
                       0.7) {
            pair.activeDenseCell = denseCell;
            pair.activeEdgeIndex = edgeIndex;
            pair.found = true;
            break;
        }
    }
    return pair;
}

[[nodiscard]] inline std::optional<planetColumns::PlanetColumns> initializeLevelThreeFixture(
    int& failures, bool enableAtmosphere, bool uniformInsolationControl, const char* label) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.uniformInsolationControl = uniformInsolationControl;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), label);
    if (!initialized) {
        return std::nullopt;
    }
    return std::move(*initialized);
}

inline void assignCrustalColumnState(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                     double mantleTemperatureKelvin, double lithosphereThicknessMeters,
                                     double basaltThicknessMeters, double felsicThicknessMeters,
                                     double cratonicKeelThicknessMeters) noexcept {
    constexpr double surfaceTemperatureKelvin = 285.0;
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
    columns.lithosphereThicknessMeters[cellIndex] = lithosphereThicknessMeters;
    columns.basaltThicknessMeters[cellIndex] = basaltThicknessMeters;
    columns.felsicThicknessMeters[cellIndex] = felsicThicknessMeters;
    columns.basaltMassKilograms[cellIndex] =
        basaltThicknessMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
    columns.felsicMassKilograms[cellIndex] =
        felsicThicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
    columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelThicknessMeters;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, cellIndex);
    const double totalCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                  columns.surfaceIronMassKilograms[cellIndex];
    const double felsicFraction =
        totalCrustMass > 0.0 ? (columns.felsicMassKilograms[cellIndex] / totalCrustMass) : 0.0;
    const double ironFraction =
        totalCrustMass > 0.0 ? (columns.surfaceIronMassKilograms[cellIndex] / totalCrustMass) : 0.0;
    columns.crustInternalEnergyJoules[cellIndex] =
        totalCrustMass *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(surfaceTemperatureKelvin, felsicFraction, ironFraction);
    columns.mantleInternalEnergyJoules[cellIndex] =
        columns.mantleMassKilograms[cellIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
}

} // namespace derivean::simulation::test::crustalSpreadingFixtures
