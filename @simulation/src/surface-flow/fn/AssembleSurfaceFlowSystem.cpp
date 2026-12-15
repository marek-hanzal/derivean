#include "surface-flow/fn/AssembleSurfaceFlowSystem.hpp"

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

} // namespace

void assembleSurfaceFlowSystem(const SurfaceFlowGraph& graph, const SurfaceFlowState& state, double stepDurationSeconds,
                               const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace,
                               core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();

    workspace.initialHeadsMeters.resize(cellCount);
    workspace.cellEffectiveViscositiesPascalSeconds.resize(cellCount);
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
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
    });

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
                edgeViscosity = 0.5 * (workspace.cellEffectiveViscositiesPascalSeconds[edge.firstCellIndex] +
                                       workspace.cellEffectiveViscositiesPascalSeconds[edge.secondCellIndex]);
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

            // Preserve binary64 diagonal dominance on geological Deep-Time steps while relaxing to <1e-7 flatness.
            const double minimumArea = std::min(graph.cellAreasSquareMeters[edge.firstCellIndex],
                                                graph.cellAreasSquareMeters[edge.secondCellIndex]);
            const double maximumMatrixWeight = 1.0e9 * minimumArea;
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

    workspace.diagonalEntriesSquareMeters.resize(cellCount);
    workspace.rightHandSideCubicMeters.resize(cellCount);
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

            const std::uint32_t incidenceBegin = graph.cellEdgeOffsets[cellIndex];
            const std::uint32_t incidenceEnd = graph.cellEdgeOffsets[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = graph.cellEdgeIndices[incidence];
                const double sign = static_cast<double>(graph.cellEdgeSigns[incidence]);
                diagonal += workspace.edgeMatrixWeightsSquareMeters[edgeIndex];
                rightHandSide -= stepDurationSeconds * sign * graph.edges[edgeIndex].edgeLengthMeters *
                                 workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex];
            }
            workspace.diagonalEntriesSquareMeters[cellIndex] = diagonal;
            workspace.rightHandSideCubicMeters[cellIndex] = rightHandSide;
        }
    });
}

} // namespace derivean::simulation::surfaceFlow
