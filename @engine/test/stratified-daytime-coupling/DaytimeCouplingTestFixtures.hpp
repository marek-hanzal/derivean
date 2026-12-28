#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::test::daytimeCouplingFixture {

struct CoupledFlowFixture {
    simulation::surfaceFlow::SurfaceFlowGraph graph{};
    simulation::surfaceFlow::SurfaceFlowState state{};
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>> solutes{};
    stratifiedDaytimeCoupling::CoupledSurfaceFlowTarget target{};
};

[[nodiscard]] inline CoupledFlowFixture buildAlignedAqueousFlowFixture(
    const stratifiedContinuum::StratifiedMatterVolume& volume, double gravityMetersPerSecondSquared = 9.80665) {
    CoupledFlowFixture fixture{};
    auto builtGraph = simulation::surfaceFlow::buildRegularGridSurfaceFlowGraph(
        volume.columnCountEast, volume.columnCountNorth, volume.columnSpacingMeters);
    fixture.graph = std::move(*builtGraph);

    const std::size_t cellCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    fixture.state.cells.resize(cellCount);
    fixture.state.edgeUnitDischargesSquareMetersPerSecond.assign(fixture.graph.edges.size(), 0.0);
    fixture.solutes.assign(cellCount, {});

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = fixture.state.cells[cellIndex];
        cell.bedElevationMeters =
            stratifiedDaytimeCoupling::computeStratifiedColumnTopElevationMeters(volume, cellIndex);
        cell.mobileDepthMeters = 0.0;
        cell.accretedBedThicknessMeters = 0.0;
        cell.temperatureKelvin = 293.15;
        cell.densityKilogramsPerCubicMeter = 1'000.0;
        cell.liquidMassFraction = 1.0;
        cell.specificHeatCapacityJoulesPerKilogramKelvin = 4'184.0;
        cell.latentHeatOfFusionJoulesPerKilogram = 333'550.0;
        cell.solidusTemperatureKelvin = 273.15;
        cell.liquidusTemperatureKelvin = 273.15;
        cell.liquidViscosityPascalSeconds = 1.0e-3;
        cell.solidReferenceViscosityPascalSeconds = 1.0e14;
        cell.meltPercolationThreshold = 0.40;
        cell.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
        cell.substrateTemperatureKelvin = 293.15;
        cell.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    }

    fixture.target.graph = &fixture.graph;
    fixture.target.state = &fixture.state;
    fixture.target.cellDissolvedSoluteMassKilogramsPerSquareMeter = &fixture.solutes;
    fixture.target.cellCountEast = volume.columnCountEast;
    fixture.target.cellCountRow = volume.columnCountNorth;
    fixture.target.cellSpacingMeters = volume.columnSpacingMeters;
    fixture.target.originEastMeters = volume.originEastMeters;
    fixture.target.originNorthMeters = volume.originNorthMeters;
    fixture.target.rowIncreasesNorth = true;
    fixture.target.carrierFluidPropertyRowIndex = stratifiedContinuum::aqueousCarrierFluidRowIndex;
    fixture.target.solverConfiguration = simulation::surfaceFlow::SurfaceFlowConfiguration{
        .conjugateGradientRelativeTolerance = 1.0e-11,
        .maximumConjugateGradientIterations = 512U,
        .freeSurfaceImplicitnessTheta = 1.0,
        .enableThermalEvolution = false,
        .enablePhaseExchange = false,
        .enableViscousHeating = false,
        .coolDryBedSurface = false,
    };
    return fixture;
}

[[nodiscard]] inline double sumChannelBandDepthMeters(const simulation::surfaceFlow::SurfaceFlowState& state,
                                                      std::uint32_t eastCount, std::uint32_t eastBegin,
                                                      std::uint32_t eastEnd, std::uint32_t northBegin,
                                                      std::uint32_t northEnd) noexcept {
    double depthSum = 0.0;
    for (std::uint32_t northIndex = northBegin; northIndex <= northEnd; ++northIndex) {
        for (std::uint32_t eastIndex = eastBegin; eastIndex <= eastEnd; ++eastIndex) {
            depthSum += state.cells[static_cast<std::size_t>(northIndex) * eastCount + eastIndex].mobileDepthMeters;
        }
    }
    return depthSum;
}

} // namespace derivean::engine::test::daytimeCouplingFixture
