#include "surface-flow/fn/AssembleSurfaceFlowSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double computeCellHeadMeters(const SurfaceFlowCellState& cell) noexcept {
    const double safeGravity = std::max(cell.gravityMetersPerSecondSquared, 1.0e-6);
    return cell.bedElevationMeters + cell.mobileDepthMeters + cell.tidalPotentialJoulesPerKilogram / safeGravity;
}

void sortCompressedRowEntries(std::uint32_t* neighborCells, double* neighborWeights, std::size_t count) noexcept {
    for (std::size_t index = 1U; index < count; ++index) {
        const std::uint32_t keyCell = neighborCells[index];
        const double keyWeight = neighborWeights[index];
        std::size_t position = index;
        while (position > 0U && neighborCells[position - 1U] > keyCell) {
            neighborCells[position] = neighborCells[position - 1U];
            neighborWeights[position] = neighborWeights[position - 1U];
            --position;
        }
        neighborCells[position] = keyCell;
        neighborWeights[position] = keyWeight;
    }
}

} // namespace

void assembleSurfaceFlowSystem(const SurfaceFlowGraph& graph, const SurfaceFlowState& state, double stepDurationSeconds,
                               const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace,
                               core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();
    const std::size_t cellChunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;

    workspace.initialHeadsMeters.resize(cellCount);
    workspace.cellEffectiveViscositiesPascalSeconds.resize(cellCount);
    workspace.chunkPartialSums.resize(cellChunkCount);
    workspace.chunkSecondaryPartialSums.resize(cellChunkCount);
    workspace.chunkTertiaryPartialSums.resize(cellChunkCount);

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkMobileVolume{};
        world::CompensatedSum chunkTotalVolume{};
        world::CompensatedSum chunkTotalMass{};
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double totalVolume = (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area;
            world::accumulate(chunkMobileVolume, cell.mobileDepthMeters * area);
            world::accumulate(chunkTotalVolume, totalVolume);
            world::accumulate(chunkTotalMass, totalVolume * cell.densityKilogramsPerCubicMeter);
            workspace.initialHeadsMeters[cellIndex] = computeCellHeadMeters(cell);
            workspace.cellEffectiveViscositiesPascalSeconds[cellIndex] =
                rheology::computeEffectiveShearViscosityPascalSeconds(rheology::ShearViscosityInputs{
                    .temperatureKelvin = cell.temperatureKelvin,
                    .solidusTemperatureKelvin = cell.solidusTemperatureKelvin,
                    .liquidusTemperatureKelvin = cell.liquidusTemperatureKelvin,
                    .liquidFraction = cell.liquidMassFraction,
                    .liquidViscosityPascalSeconds = cell.liquidViscosityPascalSeconds,
                    .solidReferenceViscosityPascalSeconds = cell.solidReferenceViscosityPascalSeconds,
                    .meltPercolationThreshold = cell.meltPercolationThreshold,
                });
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkMobileVolume);
        workspace.chunkSecondaryPartialSums[chunkIndex] = world::combined(chunkTotalVolume);
        workspace.chunkTertiaryPartialSums[chunkIndex] = world::combined(chunkTotalMass);
    });

    world::CompensatedSum initialMobileVolumeSum{};
    world::CompensatedSum initialTotalVolumeSum{};
    world::CompensatedSum initialTotalMassSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(initialMobileVolumeSum, workspace.chunkPartialSums[chunkIndex]);
        world::accumulate(initialTotalVolumeSum, workspace.chunkSecondaryPartialSums[chunkIndex]);
        world::accumulate(initialTotalMassSum, workspace.chunkTertiaryPartialSums[chunkIndex]);
    }
    workspace.initialMobileVolumeCubicMeters = world::combined(initialMobileVolumeSum);
    workspace.initialTotalVolumeCubicMeters = world::combined(initialTotalVolumeSum);
    workspace.initialTotalMassKilograms = world::combined(initialTotalMassSum);

    workspace.edgeWetDepthsMeters.resize(edgeCount);
    workspace.edgeDragFactors.resize(edgeCount);
    workspace.edgeConductivitiesCubicMetersPerSecond.resize(edgeCount);
    workspace.edgeMatrixWeightsSquareMeters.resize(edgeCount);
    workspace.edgeViscositiesPascalSeconds.resize(edgeCount);
    workspace.edgeDensitiesKilogramsPerCubicMeter.resize(edgeCount);
    workspace.edgeExplicitDischargesSquareMetersPerSecond.resize(edgeCount);

    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        for (std::size_t edgeIndex = begin; edgeIndex < end; ++edgeIndex) {
            const auto& edge = graph.edges[edgeIndex];
            const auto& first = state.cells[edge.firstCellIndex];
            const auto& second = state.cells[edge.secondCellIndex];
            const double firstHead = workspace.initialHeadsMeters[edge.firstCellIndex];
            const double secondHead = workspace.initialHeadsMeters[edge.secondCellIndex];
            const bool firstWet = first.mobileDepthMeters > configuration.wettingThresholdMeters;
            const bool secondWet = second.mobileDepthMeters > configuration.wettingThresholdMeters;

            double wetDepth = 0.0;
            double edgeViscosity = 0.0;
            double edgeDensity = 0.0;
            double edgeGravity = 0.0;
            if (firstWet && secondWet) {
                const double sill = std::max(first.bedElevationMeters, second.bedElevationMeters);
                const double maximumSurface = std::max(first.bedElevationMeters + first.mobileDepthMeters,
                                                       second.bedElevationMeters + second.mobileDepthMeters);
                if (maximumSurface > sill) {
                    wetDepth =
                        std::min(0.5 * (first.mobileDepthMeters + second.mobileDepthMeters), maximumSurface - sill);
                }
                // Depth-weighted log-linear (geometric) viscosity eliminates the 10-order wetting-front viscosity
                // cliff at h = wettingThreshold while keeping thick frozen mush barriers strongly resistive.
                const double firstViscosity =
                    std::max(workspace.cellEffectiveViscositiesPascalSeconds[edge.firstCellIndex], 1.0e-12);
                const double secondViscosity =
                    std::max(workspace.cellEffectiveViscositiesPascalSeconds[edge.secondCellIndex], 1.0e-12);
                if (firstViscosity == secondViscosity) {
                    edgeViscosity = firstViscosity;
                } else {
                    const double depthSum = first.mobileDepthMeters + second.mobileDepthMeters;
                    const double firstWeight = depthSum > 0.0 ? (first.mobileDepthMeters / depthSum) : 0.5;
                    edgeViscosity = std::exp(firstWeight * std::log(firstViscosity) +
                                             (1.0 - firstWeight) * std::log(secondViscosity));
                }
                edgeDensity = 0.5 * (first.densityKilogramsPerCubicMeter + second.densityKilogramsPerCubicMeter);
                edgeGravity = 0.5 * (first.gravityMetersPerSecondSquared + second.gravityMetersPerSecondSquared);
            } else if (firstWet || secondWet) {
                const std::uint32_t wetIndex = firstWet ? edge.firstCellIndex : edge.secondCellIndex;
                const auto& wetCell = firstWet ? first : second;
                const auto& dryCell = firstWet ? second : first;
                const double wetHead = firstWet ? firstHead : secondHead;
                const double dryHead = firstWet ? secondHead : firstHead;
                const double wetSurface = wetCell.bedElevationMeters + wetCell.mobileDepthMeters;
                if (wetHead > dryHead && wetSurface > dryCell.bedElevationMeters) {
                    wetDepth = std::min(wetCell.mobileDepthMeters, wetSurface - dryCell.bedElevationMeters);
                    edgeViscosity = workspace.cellEffectiveViscositiesPascalSeconds[wetIndex];
                    edgeDensity = wetCell.densityKilogramsPerCubicMeter;
                    edgeGravity = wetCell.gravityMetersPerSecondSquared;
                }
            }

            workspace.edgeWetDepthsMeters[edgeIndex] = wetDepth;
            workspace.edgeViscositiesPascalSeconds[edgeIndex] = edgeViscosity;
            workspace.edgeDensitiesKilogramsPerCubicMeter[edgeIndex] = edgeDensity;
            if (!(wetDepth > 0.0) || !(edgeDensity > 0.0) || !(edgeGravity > 0.0)) {
                workspace.edgeDragFactors[edgeIndex] = 0.0;
                workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] = 0.0;
                workspace.edgeMatrixWeightsSquareMeters[edgeIndex] = 0.0;
                workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] = 0.0;
                continue;
            }

            const double effectiveDepth = std::max(wetDepth, configuration.minimumMobileDepthMeters);
            const double inverseDepthSquared = 1.0 / (effectiveDepth * effectiveDepth);
            const double kinematicViscosity = edgeViscosity / edgeDensity;
            const double previousDischarge = state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
            const double dragRate =
                (3.0 * kinematicViscosity + configuration.turbulentDragCoefficient * std::abs(previousDischarge)) *
                inverseDepthSquared;
            const double dragProduct = stepDurationSeconds * dragRate;
            const double dragFactor =
                (!std::isfinite(dragProduct) || dragProduct > 1.0e100) ? 0.0 : (1.0 / (1.0 + dragProduct));
            double conductivity = dragFactor * stepDurationSeconds * edgeGravity * wetDepth;
            double matrixWeight =
                stepDurationSeconds * (edge.edgeLengthMeters / edge.centerDistanceMeters) * conductivity;

            // Preserve binary64 diagonal dominance on geological Deep-Time steps while relaxing to <1 mm flatness.
            const double minimumArea = std::min(graph.cellAreasSquareMeters[edge.firstCellIndex],
                                                graph.cellAreasSquareMeters[edge.secondCellIndex]);
            const double maximumMatrixWeight = 1.0e8 * minimumArea;
            if (matrixWeight > maximumMatrixWeight) {
                conductivity *= (maximumMatrixWeight / matrixWeight);
                matrixWeight = maximumMatrixWeight;
            }

            workspace.edgeDragFactors[edgeIndex] = dragFactor;
            workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] = conductivity;
            workspace.edgeMatrixWeightsSquareMeters[edgeIndex] = matrixWeight;
            workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] =
                dragFactor * previousDischarge - conductivity * ((secondHead - firstHead) / edge.centerDistanceMeters);
        }
    });

    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    workspace.diagonalEntriesSquareMeters.resize(cellCount);
    workspace.rightHandSideCubicMeters.resize(cellCount);
    workspace.compressedRowOffsets.resize(cellCount + 1U);
    workspace.compressedNeighborCells.resize(totalIncidences);
    workspace.compressedNeighborWeights.resize(totalIncidences);

    const auto* edgesData = graph.edges.data();
    const auto* edgeWeightsData = workspace.edgeMatrixWeightsSquareMeters.data();
    const auto* explicitDischargesData = workspace.edgeExplicitDischargesSquareMetersPerSecond.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const bool activeBoundary =
                cell.boundaryRelaxationRatePerSecond > 0.0 &&
                (cell.mobileDepthMeters > 0.0 || cell.boundaryPrescribedHeadMeters > cell.bedElevationMeters);
            const double relaxation = activeBoundary ? cell.boundaryRelaxationRatePerSecond : 0.0;
            double diagonal = area * (1.0 + stepDurationSeconds * relaxation);
            double rightHandSide = activeBoundary
                                       ? (-area * stepDurationSeconds * relaxation *
                                          (workspace.initialHeadsMeters[cellIndex] - cell.boundaryPrescribedHeadMeters))
                                       : 0.0;

            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            workspace.compressedRowOffsets[cellIndex] = static_cast<std::size_t>(incidenceBegin);
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const auto& edge = edgesData[edgeIndex];
                const double sign = static_cast<double>(edgeSignsData[incidence]);
                const double weight = edgeWeightsData[edgeIndex];
                diagonal += weight;
                rightHandSide -= stepDurationSeconds * sign * edge.edgeLengthMeters * explicitDischargesData[edgeIndex];
                workspace.compressedNeighborCells[incidence] =
                    edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex) ? edge.secondCellIndex
                                                                                 : edge.firstCellIndex;
                workspace.compressedNeighborWeights[incidence] = weight;
            }
            sortCompressedRowEntries(workspace.compressedNeighborCells.data() + incidenceBegin,
                                     workspace.compressedNeighborWeights.data() + incidenceBegin,
                                     static_cast<std::size_t>(incidenceEnd - incidenceBegin));
            workspace.diagonalEntriesSquareMeters[cellIndex] = diagonal;
            workspace.rightHandSideCubicMeters[cellIndex] = rightHandSide;
        }
    });
    workspace.compressedRowOffsets[cellCount] = totalIncidences;
    workspace.hasPreparedCompressedMatrix = true;
}

} // namespace derivean::simulation::surfaceFlow
