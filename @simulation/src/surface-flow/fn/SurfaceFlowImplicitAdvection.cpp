#include "surface-flow/fn/SurfaceFlowThermalAdvection.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow::detail {

void solveImplicitPassThroughAdvection(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();
    const double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* initialEnergiesData = workspace.initialSpecificEnergiesJoulesPerKilogram.data();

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
            double chunkMaximumRelativeDelta = 0.0;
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
                const double boundaryInflowVolume = std::max(0.0, workspace.boundaryVolumeFluxesCubicMeters[cellIndex]);
                double rightHandSideMass = initialVolume * cell.densityKilogramsPerCubicMeter;
                double rightHandSideEnergy = rightHandSideMass * initialEnergiesData[cellIndex];
                if (boundaryInflowVolume > 0.0) {
                    const double inflowMass = boundaryInflowVolume * cell.densityKilogramsPerCubicMeter;
                    const double inflowTemperatureKelvin =
                        cell.boundaryTemperatureKelvin > 0.0 ? cell.boundaryTemperatureKelvin : cell.temperatureKelvin;
                    rightHandSideMass += inflowMass;
                    rightHandSideEnergy +=
                        inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, inflowTemperatureKelvin);
                }
                const std::uint32_t incidenceBegin = offsetsData[cellIndex];
                const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
                for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                    const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                    const double signedFlux = static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndex];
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
                chunkMaximumRelativeDelta = std::max(
                    {chunkMaximumRelativeDelta, std::abs(nextMassDensity - currentMassDensity[cellIndex]) / massScale,
                     std::abs(nextEnergyDensity - currentEnergyDensity[cellIndex]) / energyScale});
            }
            workspace.chunkMaximumValues[chunkIndex] = chunkMaximumRelativeDelta;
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
        world::CompensatedSum chunkBoundaryEnergy{};
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            if (boundaryVolume > 0.0) {
                const double inflowMass = cell.densityKilogramsPerCubicMeter * boundaryVolume;
                const double inflowTemperatureKelvin =
                    cell.boundaryTemperatureKelvin > 0.0 ? cell.boundaryTemperatureKelvin : cell.temperatureKelvin;
                world::accumulate(chunkBoundaryMass, inflowMass);
                world::accumulate(chunkBoundaryEnergy, inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogram(
                                                                        cell, inflowTemperatureKelvin));
            } else if (boundaryVolume < 0.0) {
                world::accumulate(chunkBoundaryMass, solvedMassDensity[cellIndex] * boundaryVolume);
                world::accumulate(chunkBoundaryEnergy, solvedEnergyDensity[cellIndex] * boundaryVolume);
            }
            workspace.nextMobileMassesKilograms[cellIndex] =
                nextVolume > 0.0 ? (nextVolume * solvedMassDensity[cellIndex]) : 0.0;
            workspace.nextThermalEnergiesJoules[cellIndex] =
                nextVolume > 0.0 ? (nextVolume * solvedEnergyDensity[cellIndex]) : 0.0;
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
        workspace.chunkSecondaryPartialSums[chunkIndex] = world::combined(chunkBoundaryEnergy);
    });
}

} // namespace derivean::simulation::surfaceFlow::detail
