// Cohesive parallel surface-flow thermal & phase-transfer update (~375 lines): performs deterministic
// cell-gather upwind advection (with exact implicit M-matrix conservation when CFL > 1), viscous heating injection,
// true-mass implicit radiative cooling (zero thin-film phantom mass), and enthalpy-conserving freezing/remelting.
#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

} // namespace

SurfaceFlowThermalOutcome evolveSurfaceFlowThermalsAndPhase(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                            double stepDurationSeconds,
                                                            const SurfaceFlowConfiguration& configuration,
                                                            SurfaceFlowWorkspace& workspace,
                                                            core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;

    workspace.initialSpecificEnergiesJoulesPerKilogram.resize(cellCount);
    workspace.cellInflowMassesKilograms.resize(cellCount);
    workspace.nextMobileMassesKilograms.resize(cellCount);
    workspace.nextThermalEnergiesJoules.resize(cellCount);
    workspace.cellViscousHeatingJoules.resize(cellCount);
    workspace.advectionDiagonalVolumesCubicMeters.resize(cellCount);
    workspace.chunkPartialSums.resize(chunkCount);
    workspace.chunkFlags.resize(chunkCount);
    workspace.chunkMaximumValues.resize(chunkCount);

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex] =
                computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        }
    });

    // Deterministic parallel cell-gather upwind advection and mass/energy reconstruction (1T == NT bit-exact).
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();
    const double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* initialEnergiesData = workspace.initialSpecificEnergiesJoulesPerKilogram.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkBoundaryMass{};
        bool chunkHasPassThrough = false;
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double initialVolume = cell.mobileDepthMeters * area;
            const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            const double boundaryInflowVolume = std::max(0.0, boundaryVolume);
            const double boundaryOutflowVolume = std::max(0.0, -boundaryVolume);

            double gatheredOutflowVolume = 0.0;
            double gatheredInflowMass = 0.0;
            double gatheredInflowEnergy = 0.0;
            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double signedFlux = static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndex];
                if (signedFlux > 0.0) {
                    gatheredOutflowVolume += signedFlux;
                } else if (signedFlux < 0.0) {
                    const auto& edge = edgesData[edgeIndex];
                    const std::uint32_t donor = edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex)
                                                    ? edge.secondCellIndex
                                                    : edge.firstCellIndex;
                    const double movedVolume = -signedFlux;
                    const double movedMass = state.cells[donor].densityKilogramsPerCubicMeter * movedVolume;
                    gatheredInflowMass += movedMass;
                    gatheredInflowEnergy += movedMass * initialEnergiesData[donor];
                }
            }
            workspace.cellInflowMassesKilograms[cellIndex] = gatheredInflowMass;

            const double totalOutflowVolume = gatheredOutflowVolume + boundaryOutflowVolume;
            workspace.advectionDiagonalVolumesCubicMeters[cellIndex] = nextVolume + totalOutflowVolume;
            if (totalOutflowVolume > initialVolume + 1.0e-12 * std::max(initialVolume, 1.0)) {
                chunkHasPassThrough = true;
            }

            double totalInflowMass = gatheredInflowMass;
            double totalInflowEnergy = gatheredInflowEnergy;
            if (boundaryVolume != 0.0) {
                world::accumulate(chunkBoundaryMass, cell.densityKilogramsPerCubicMeter * boundaryVolume);
            }
            if (boundaryInflowVolume > 0.0) {
                const double inflowMass = cell.densityKilogramsPerCubicMeter * boundaryInflowVolume;
                const double inflowTemperatureKelvin =
                    cell.boundaryTemperatureKelvin > 0.0 ? cell.boundaryTemperatureKelvin : cell.temperatureKelvin;
                totalInflowMass += inflowMass;
                totalInflowEnergy +=
                    inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, inflowTemperatureKelvin);
            }

            if (!(nextVolume > 0.0)) {
                workspace.nextMobileMassesKilograms[cellIndex] = 0.0;
                workspace.nextThermalEnergiesJoules[cellIndex] = 0.0;
            } else {
                const double remainingVolume = std::max(0.0, initialVolume - totalOutflowVolume);
                const double remainingMass = cell.densityKilogramsPerCubicMeter * remainingVolume;
                const double remainingEnergy = remainingMass * initialEnergiesData[cellIndex];
                workspace.nextMobileMassesKilograms[cellIndex] = remainingMass + totalInflowMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = remainingEnergy + totalInflowEnergy;
            }
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
        workspace.chunkFlags[chunkIndex] = chunkHasPassThrough ? 1U : 0U;
    });

    const bool anyPassThroughCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
        return flag != 0U;
    });

    // When any cell has CFL > 1 (totalOutflowVolume > initialVolume), solve the exact conservative implicit upwind
    // M-matrix system D_i * q_i - sum_{j->i} F_e * q_j = V_i^0 * q_i^0 + V_bnd,in * q_bnd,in for both mass density
    // rho_i and internal energy density (rho * u)_i. Because every interior edge flux cancels identically across
    // donor and receiver, both total mass and total thermal energy are conserved to < 1e-12 for arbitrary CFL.
    if (anyPassThroughCell) {
        workspace.advectionMassDensityCurrent.resize(cellCount);
        workspace.advectionMassDensityNext.resize(cellCount);
        workspace.advectionEnergyDensityCurrent.resize(cellCount);
        workspace.advectionEnergyDensityNext.resize(cellCount);

        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const double density = state.cells[cellIndex].densityKilogramsPerCubicMeter;
                workspace.advectionMassDensityCurrent[cellIndex] = density;
                workspace.advectionEnergyDensityCurrent[cellIndex] = density * initialEnergiesData[cellIndex];
            }
        });

        constexpr int maximumImplicitAdvectionSweeps = 256;
        for (int sweep = 0; sweep < maximumImplicitAdvectionSweeps; ++sweep) {
            const double* currentMassDensity = workspace.advectionMassDensityCurrent.data();
            const double* currentEnergyDensity = workspace.advectionEnergyDensityCurrent.data();
            dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
                const std::size_t begin = chunkIndex * parallelCellChunkSize;
                const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
                double chunkMaxRelativeDelta = 0.0;
                for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const double diagonalVolume = workspace.advectionDiagonalVolumesCubicMeters[cellIndex];
                    if (!(diagonalVolume > 0.0)) {
                        workspace.advectionMassDensityNext[cellIndex] = currentMassDensity[cellIndex];
                        workspace.advectionEnergyDensityNext[cellIndex] = currentEnergyDensity[cellIndex];
                        continue;
                    }
                    const auto& cell = state.cells[cellIndex];
                    const double area = graph.cellAreasSquareMeters[cellIndex];
                    const double initialVolume = cell.mobileDepthMeters * area;
                    const double boundaryInflowVolume =
                        std::max(0.0, workspace.boundaryVolumeFluxesCubicMeters[cellIndex]);
                    double rightHandSideMass = initialVolume * cell.densityKilogramsPerCubicMeter;
                    double rightHandSideEnergy = rightHandSideMass * initialEnergiesData[cellIndex];
                    if (boundaryInflowVolume > 0.0) {
                        const double inflowMass = boundaryInflowVolume * cell.densityKilogramsPerCubicMeter;
                        const double inflowTemperatureKelvin = cell.boundaryTemperatureKelvin > 0.0
                                                                   ? cell.boundaryTemperatureKelvin
                                                                   : cell.temperatureKelvin;
                        rightHandSideMass += inflowMass;
                        rightHandSideEnergy += inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogram(
                                                                cell, inflowTemperatureKelvin);
                    }
                    const std::uint32_t incidenceBegin = offsetsData[cellIndex];
                    const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
                    for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                        const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                        const double signedFlux =
                            static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndex];
                        if (signedFlux < 0.0) {
                            const auto& edge = edgesData[edgeIndex];
                            const std::uint32_t donor = edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex)
                                                            ? edge.secondCellIndex
                                                            : edge.firstCellIndex;
                            const double inflowVolume = -signedFlux;
                            rightHandSideMass += inflowVolume * currentMassDensity[donor];
                            rightHandSideEnergy += inflowVolume * currentEnergyDensity[donor];
                        }
                    }
                    const double nextMassDensity = rightHandSideMass / diagonalVolume;
                    const double nextEnergyDensity = rightHandSideEnergy / diagonalVolume;
                    workspace.advectionMassDensityNext[cellIndex] = nextMassDensity;
                    workspace.advectionEnergyDensityNext[cellIndex] = nextEnergyDensity;
                    const double massScale = std::max(std::abs(nextMassDensity), 1.0);
                    const double energyScale = std::max(std::abs(nextEnergyDensity), 1.0);
                    chunkMaxRelativeDelta = std::max(
                        {chunkMaxRelativeDelta, std::abs(nextMassDensity - currentMassDensity[cellIndex]) / massScale,
                         std::abs(nextEnergyDensity - currentEnergyDensity[cellIndex]) / energyScale});
                }
                workspace.chunkMaximumValues[chunkIndex] = chunkMaxRelativeDelta;
            });
            workspace.advectionMassDensityCurrent.swap(workspace.advectionMassDensityNext);
            workspace.advectionEnergyDensityCurrent.swap(workspace.advectionEnergyDensityNext);
            const double maximumRelativeDelta =
                chunkCount > 0U ? *std::ranges::max_element(workspace.chunkMaximumValues) : 0.0;
            if (maximumRelativeDelta <= 1.0e-14) {
                break;
            }
        }

        const double* solvedMassDensity = workspace.advectionMassDensityCurrent.data();
        const double* solvedEnergyDensity = workspace.advectionEnergyDensityCurrent.data();
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            world::CompensatedSum chunkBoundaryMass{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto& cell = state.cells[cellIndex];
                const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
                const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
                if (boundaryVolume > 0.0) {
                    world::accumulate(chunkBoundaryMass, cell.densityKilogramsPerCubicMeter * boundaryVolume);
                } else if (boundaryVolume < 0.0) {
                    world::accumulate(chunkBoundaryMass, solvedMassDensity[cellIndex] * boundaryVolume);
                }
                workspace.nextMobileMassesKilograms[cellIndex] =
                    nextVolume > 0.0 ? (nextVolume * solvedMassDensity[cellIndex]) : 0.0;
                workspace.nextThermalEnergiesJoules[cellIndex] =
                    nextVolume > 0.0 ? (nextVolume * solvedEnergyDensity[cellIndex]) : 0.0;
            }
            workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
        });
    }

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            state.cells[cellIndex].mobileDepthMeters =
                workspace.nextMobileVolumesCubicMeters[cellIndex] / graph.cellAreasSquareMeters[cellIndex];
        }
    });

    world::CompensatedSum boundaryMassSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(boundaryMassSum, workspace.chunkPartialSums[chunkIndex]);
    }

    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    std::vector<SurfaceFlowThermalOutcome> chunkOutcomes(chunkCount);
    const double* edgeViscousData = workspace.edgeViscousHeatingJoules.data();
    const double* nextVolumesData = workspace.nextMobileVolumesCubicMeters.data();
    const double* nextMassesData = workspace.nextMobileMassesKilograms.data();
    const double* cellAreasData = graph.cellAreasSquareMeters.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkRadiated{};
        world::CompensatedSum chunkSolar{};
        world::CompensatedSum chunkConduction{};
        world::CompensatedSum chunkSolidified{};
        world::CompensatedSum chunkFinalMobileVolume{};
        world::CompensatedSum chunkFinalTotalVolume{};
        world::CompensatedSum chunkFinalTotalMass{};

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            auto& cell = state.cells[cellIndex];
            const double area = cellAreasData[cellIndex];
            const double nextMass = nextMassesData[cellIndex];
            const double nextVolume = nextVolumesData[cellIndex];

            // Mass-weighted viscous dissipation cell-gather over incident edges (reads only immutable pre-phase state).
            double cellViscousHeat = 0.0;
            const double selfMass = (nextVolume / area) > configuration.wettingThresholdMeters ? nextMass : 0.0;
            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double viscousHeat = edgeViscousData[edgeIndex];
                if (!(viscousHeat > 0.0)) {
                    continue;
                }
                const auto& edge = edgesData[edgeIndex];
                const std::uint32_t otherCell = edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex)
                                                    ? edge.secondCellIndex
                                                    : edge.firstCellIndex;
                const double otherMass =
                    (nextVolumesData[otherCell] / cellAreasData[otherCell]) > configuration.wettingThresholdMeters
                        ? nextMassesData[otherCell]
                        : 0.0;
                const double combinedMass = selfMass + otherMass;
                if (combinedMass > 0.0) {
                    cellViscousHeat += viscousHeat * (selfMass / combinedMass);
                }
            }
            workspace.cellViscousHeatingJoules[cellIndex] = cellViscousHeat;

            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters && nextMass > 0.0) {
                const bool unchangedThermalParcel =
                    !anyPassThroughCell && !(workspace.cellInflowMassesKilograms[cellIndex] > 0.0) &&
                    !(workspace.boundaryVolumeFluxesCubicMeters[cellIndex] > 0.0) && !(cellViscousHeat > 0.0);
                double advectedTemperature = cell.temperatureKelvin;
                double advectedLiquid = cell.liquidMassFraction;
                double advectedSpecificEnergy = initialEnergiesData[cellIndex];
                double advectedAndHeatedEnergy = nextMass * advectedSpecificEnergy;
                if (!unchangedThermalParcel) {
                    cell.densityKilogramsPerCubicMeter = nextMass / nextVolume;
                    advectedAndHeatedEnergy = workspace.nextThermalEnergiesJoules[cellIndex] + cellViscousHeat;
                    advectedSpecificEnergy = advectedAndHeatedEnergy / nextMass;
                    recoverCellTemperatureAndLiquidFraction(cell, advectedSpecificEnergy, advectedTemperature,
                                                            advectedLiquid);
                }
                if (configuration.enableThermalEvolution) {
                    // Solve backward-Euler thermal balance using TRUE nextMass (zero <2.5 cm phantom thermal mass).
                    cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                        cell, nextMass, area, stepDurationSeconds, advectedAndHeatedEnergy,
                        configuration.spaceTemperatureKelvin, advectedTemperature);
                    cell.liquidMassFraction = evaluateCellLiquidFraction(
                        cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                    const double areaStep = area * stepDurationSeconds;
                    world::accumulate(chunkRadiated,
                                      std::max(0.0, cell.surfaceEmissivity) * stefanBoltzmann *
                                          (fourthPower(cell.temperatureKelvin) - spaceTemperatureFourth) * areaStep);
                    world::accumulate(chunkSolar, (1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                                      std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) *
                                                      areaStep);
                    world::accumulate(chunkConduction,
                                      std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) *
                                          (cell.substrateTemperatureKelvin - cell.temperatureKelvin) * areaStep);
                } else {
                    cell.temperatureKelvin = advectedTemperature;
                    cell.liquidMassFraction = advectedLiquid;
                }
            } else if (configuration.enableThermalEvolution &&
                       (configuration.coolDryBedSurface || cell.accretedBedThicknessMeters > 0.0)) {
                const double bedStartTemperature =
                    (cell.accretedBedThicknessMeters > 0.0 && cell.accretedBedTemperatureKelvin > 0.0)
                        ? cell.accretedBedTemperatureKelvin
                        : cell.temperatureKelvin;
                const double thermalLayerThickness = cell.accretedBedThicknessMeters > 0.0
                                                         ? cell.accretedBedThicknessMeters
                                                         : (configuration.minimumSurfaceThermalSkinMeters > 0.0
                                                                ? configuration.minimumSurfaceThermalSkinMeters
                                                                : defaultSolidBedThermalSkinMeters);
                const double thermalLayerMass = cell.densityKilogramsPerCubicMeter * thermalLayerThickness * area;
                const double initialLayerEnergy =
                    thermalLayerMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, bedStartTemperature);
                cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                    cell, thermalLayerMass, area, stepDurationSeconds, initialLayerEnergy,
                    configuration.spaceTemperatureKelvin, bedStartTemperature);
                cell.liquidMassFraction = evaluateCellLiquidFraction(
                    cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                if (cell.accretedBedThicknessMeters > 0.0) {
                    cell.accretedBedTemperatureKelvin = cell.temperatureKelvin;
                }
            }

            if (configuration.enablePhaseExchange) {
                double solidifiedVolume = 0.0;
                applyConservativePhaseTransfer(cell, area, stepDurationSeconds, configuration, solidifiedVolume);
                world::accumulate(chunkSolidified, solidifiedVolume);
            }

            const double finalTotalVolume = (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area;
            world::accumulate(chunkFinalMobileVolume, cell.mobileDepthMeters * area);
            world::accumulate(chunkFinalTotalVolume, finalTotalVolume);
            world::accumulate(chunkFinalTotalMass, finalTotalVolume * cell.densityKilogramsPerCubicMeter);
        }

        chunkOutcomes[chunkIndex] = SurfaceFlowThermalOutcome{
            .radiatedEnergyJoules = world::combined(chunkRadiated),
            .absorbedSolarEnergyJoules = world::combined(chunkSolar),
            .substrateConductionEnergyJoules = world::combined(chunkConduction),
            .netSolidifiedVolumeCubicMeters = world::combined(chunkSolidified),
            .finalMobileVolumeCubicMeters = world::combined(chunkFinalMobileVolume),
            .finalTotalVolumeCubicMeters = world::combined(chunkFinalTotalVolume),
            .finalTotalMassKilograms = world::combined(chunkFinalTotalMass),
        };
    });

    world::CompensatedSum totalRadiated{}, totalSolar{}, totalConduction{}, totalSolidified{};
    world::CompensatedSum totalFinalMobileVolume{}, totalFinalTotalVolume{}, totalFinalTotalMass{};
    for (const auto& outcome : chunkOutcomes) {
        world::accumulate(totalRadiated, outcome.radiatedEnergyJoules);
        world::accumulate(totalSolar, outcome.absorbedSolarEnergyJoules);
        world::accumulate(totalConduction, outcome.substrateConductionEnergyJoules);
        world::accumulate(totalSolidified, outcome.netSolidifiedVolumeCubicMeters);
        world::accumulate(totalFinalMobileVolume, outcome.finalMobileVolumeCubicMeters);
        world::accumulate(totalFinalTotalVolume, outcome.finalTotalVolumeCubicMeters);
        world::accumulate(totalFinalTotalMass, outcome.finalTotalMassKilograms);
    }
    return SurfaceFlowThermalOutcome{
        .radiatedEnergyJoules = world::combined(totalRadiated),
        .absorbedSolarEnergyJoules = world::combined(totalSolar),
        .substrateConductionEnergyJoules = world::combined(totalConduction),
        .netSolidifiedVolumeCubicMeters = world::combined(totalSolidified),
        .boundaryMassFluxKilograms = world::combined(boundaryMassSum),
        .finalMobileVolumeCubicMeters = world::combined(totalFinalMobileVolume),
        .finalTotalVolumeCubicMeters = world::combined(totalFinalTotalVolume),
        .finalTotalMassKilograms = world::combined(totalFinalTotalMass),
    };
}

} // namespace derivean::simulation::surfaceFlow
