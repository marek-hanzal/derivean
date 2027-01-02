#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::simulation::test::detail {

[[nodiscard]] inline std::optional<planetColumns::PlanetColumns> buildValidatedHighwayColumnFixture(
    std::uint32_t subdivisionLevel, core::WorkQueue* workQueue = nullptr) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42ULL;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized.has_value()) {
        return std::nullopt;
    }
    auto columns = std::move(*initialized);
    const std::uint32_t cellCount = columns.columnCount();
    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 4U);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const auto& direction = columns.grid->cellDirections[columnIndex];
        const double latitude = direction.coordinateY;
        columns.surfaceTemperatureKelvin[columnIndex] = 290.0 - 45.0 * latitude * latitude;
        columns.crustTemperatureKelvin[columnIndex] = 420.0 - 30.0 * latitude * latitude;
        columns.mantleTemperatureKelvin[columnIndex] = 1620.0 + 40.0 * direction.coordinateX;
        columns.lithosphereThicknessMeters[columnIndex] = 75'000.0 + 25'000.0 * direction.coordinateZ;
        columns.surfaceLiquidFraction[columnIndex] = 0.0;
        if (columnIndex % 3U == 0U) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                columns.stratigraphy, columnIndex, 0.0,
                18'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter, 0.5F, 0U);
        }
        if (columnIndex % 5U == 0U) {
            columnStratigraphy::StratigraphicDepositionRequest request{};
            request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 4.0e5;
            request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = 8.0e4;
            request.initialPorosityFraction = 0.30F;
            request.initialCementationFraction = 0.25F;
            static_cast<void>(
                columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, columnIndex, request));
        }
        if (direction.coordinateX < 0.1) {
            columns.waterMassKilograms[columnIndex] =
                2500.0 * columns.grid->cellAreasSquareMeters[columnIndex] * 1000.0;
        }
    }
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(columns, workQueue);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        columns.lithosphereThicknessMeters[columnIndex] =
            std::max(columns.lithosphereThicknessMeters[columnIndex], columns.crustalTotalThicknessMeters[columnIndex]);
        const double basaltMass = columns.basaltMassKilograms[columnIndex];
        const double felsicMass = columns.felsicMassKilograms[columnIndex];
        const double ironMass = columns.surfaceIronMassKilograms[columnIndex];
        const double crustMass = basaltMass + felsicMass + ironMass;
        const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
        const double ironFraction = crustMass > 0.0 ? std::clamp(ironMass / crustMass, 0.0, 1.0) : 0.0;
        columns.crustInternalEnergyJoules[columnIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                            columns.crustTemperatureKelvin[columnIndex], felsicFraction, ironFraction);
        columns.mantleInternalEnergyJoules[columnIndex] =
            columns.mantleMassKilograms[columnIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(columns.mantleTemperatureKelvin[columnIndex]);
    }
    planetColumns::computeColumnIsostasy(columns, workQueue);
    return columns;
}

[[nodiscard]] inline surfaceFlow::SurfaceFlowState buildSurfaceFlowHighwayState(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const surfaceFlow::SurfaceFlowGraph& graph) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph.edges.size();
    surfaceFlow::SurfaceFlowState state{};
    state.cells.resize(cellCount);
    state.edgeUnitDischargesSquareMetersPerSecond.assign(edgeCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
        const auto& direction = grid.cellDirections[cellIndex];
        const double wave = std::sin(3.0 * direction.coordinateX) * std::cos(2.0 * direction.coordinateY);
        cell.bedElevationMeters = 200.0 * wave;
        cell.mobileDepthMeters = (wave > -0.3) ? (2.5 + 1.5 * wave) : 0.0;
        cell.temperatureKelvin = 1650.0 + 180.0 * direction.coordinateZ;
        cell.liquidMassFraction = std::clamp((cell.temperatureKelvin - 1400.0) / 600.0, 0.0, 1.0);
        cell.densityKilogramsPerCubicMeter = 2900.0;
        cell.liquidViscosityPascalSeconds = 25.0;
        cell.solidReferenceViscosityPascalSeconds = 1.0e18;
        cell.solarIrradianceWattsPerSquareMeter = 340.0;
        cell.substrateTemperatureKelvin = 1100.0;
        cell.substrateConductanceWattsPerSquareMeterKelvin = 1.5;
    }
    return state;
}

} // namespace derivean::simulation::test::detail
