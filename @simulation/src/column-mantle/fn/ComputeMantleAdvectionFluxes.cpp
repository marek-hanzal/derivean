#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "planet-columns/fn/DeterministicActiveSetCompaction.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

void computeMantleAdvectionAndOverturningMassFluxes(const planetColumns::PlanetColumns& columns,
                                                    std::span<const core::Vector3Double> mantleVelocityVectors,
                                                    double durationSeconds, MantleAdvectionContext& context,
                                                    MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.edgeMantleFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgePlateFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgePlateConvergenceAreaRateSquareMetersPerSecond.resize(edgeCount);
    workspace.edgePlateSpeedPerimeterScaleSquareMetersPerSecond.resize(edgeCount);
    workspace.edgeMantleMassRateKilogramsPerSecond.resize(edgeCount);
    workspace.edgePlateCouetteMassRateKilogramsPerSecond.resize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;

                const double mantleNormalVelocity =
                    0.5 * (core::computeDotProduct(mantleVelocityVectors[first], edge.outwardTangentFromFirst) -
                           core::computeDotProduct(mantleVelocityVectors[second], edge.outwardTangentFromSecond));
                const double plateOutwardFirst = core::computeDotProduct(
                    workspace.plateVelocityVectorsMetersPerSecond[first], edge.outwardTangentFromFirst);
                const double plateOutwardSecond = core::computeDotProduct(
                    workspace.plateVelocityVectorsMetersPerSecond[second], edge.outwardTangentFromSecond);
                const double plateNormalVelocity = 0.5 * (plateOutwardFirst - plateOutwardSecond);
                const double plateEdgeConvergence = plateOutwardFirst + plateOutwardSecond;
                const double mantleAreaFlux = mantleNormalVelocity * edge.edgeLengthMeters;
                const double plateAreaFlux = plateNormalVelocity * edge.edgeLengthMeters;
                const double plateCouetteAreaFlux = upperChannelCouettePlateEntrainmentFraction * plateAreaFlux;

                workspace.edgeMantleFluxSquareMetersPerSecond[edgeIndex] = mantleAreaFlux;
                workspace.edgePlateFluxSquareMetersPerSecond[edgeIndex] = plateAreaFlux;
                workspace.edgePlateConvergenceAreaRateSquareMetersPerSecond[edgeIndex] =
                    0.5 * plateEdgeConvergence * edge.edgeLengthMeters;
                workspace.edgePlateSpeedPerimeterScaleSquareMetersPerSecond[edgeIndex] =
                    (std::abs(plateOutwardFirst) + std::abs(plateOutwardSecond)) * edge.edgeLengthMeters;

                const bool bothEndpointsHaveMantleMass =
                    (columns.mantleMassKilograms[first] > 0.0) && (columns.mantleMassKilograms[second] > 0.0);
                if (!bothEndpointsHaveMantleMass) {
                    workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] = 0.0;
                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t mantleDonorCell = (mantleAreaFlux >= 0.0) ? first : second;
                const double mantleDonorArea = std::max(grid.cellAreasSquareMeters[mantleDonorCell], 1.0);
                workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] =
                    context.upperChannelEnergyFraction *
                    (columns.mantleMassKilograms[mantleDonorCell] / mantleDonorArea) * mantleAreaFlux;

                const std::uint32_t plateDonorCell = (plateCouetteAreaFlux >= 0.0) ? first : second;
                const double plateDonorArea = std::max(grid.cellAreasSquareMeters[plateDonorCell], 1.0);
                workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex] =
                    context.upperChannelEnergyFraction *
                    (columns.mantleMassKilograms[plateDonorCell] / plateDonorArea) * plateCouetteAreaFlux;
            }
        });

    // Pass 2 (cells): evaluate mantle/plate divergence, exact Killing-invariant plate convergence rate
    // max(0, C_i / A_i) with C_i = 0.5 * sum_e (v_i.t_ij + v_j.t_ji) * L_e (bitwise 0.0 on rigid-body rotations and
    // divergent ridges), and advective Courant exchange rate.
    workspace.cellMantleDivergencePerSecond.resize(cellCount);
    workspace.cellPlateDivergencePerSecond.resize(cellCount);
    workspace.cellPlateConvergencePerSecond.resize(cellCount);
    workspace.cellMaximumAdvectiveRatePerSecond.resize(cellCount);
    workspace.cellInsulatingLidBlanketingFactor.resize(cellCount);
    workspace.chunkMaximumAdvectiveRate.resize(context.cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellInsulatingLidBlanketingFactor[cellIndex] =
                    computeContinentalLidBlanketingFactor(columns.felsicThicknessMeters[cellIndex]);
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double mantleFluxSum = 0.0;
                double plateFluxSum = 0.0;
                double plateConvergenceAreaRateSum = 0.0;
                double plateSpeedPerimeterScaleSum = 0.0;
                double outgoingMassRate = 0.0;
                double incomingMassRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    mantleFluxSum += sign * workspace.edgeMantleFluxSquareMetersPerSecond[edgeIndex];
                    plateFluxSum += sign * workspace.edgePlateFluxSquareMetersPerSecond[edgeIndex];
                    plateConvergenceAreaRateSum +=
                        workspace.edgePlateConvergenceAreaRateSquareMetersPerSecond[edgeIndex];
                    plateSpeedPerimeterScaleSum +=
                        workspace.edgePlateSpeedPerimeterScaleSquareMetersPerSecond[edgeIndex];
                    const double combinedMassRate = workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] +
                                                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex];
                    const double signedMassRate = sign * combinedMassRate;
                    if (signedMassRate > 0.0) {
                        outgoingMassRate += signedMassRate;
                    } else {
                        incomingMassRate += -signedMassRate;
                    }
                }
                workspace.cellMantleDivergencePerSecond[cellIndex] = mantleFluxSum * inverseArea;
                workspace.cellPlateDivergencePerSecond[cellIndex] = plateFluxSum * inverseArea;
                workspace.cellPlateConvergencePerSecond[cellIndex] =
                    (plateConvergenceAreaRateSum > 1.0e-12 * plateSpeedPerimeterScaleSum)
                        ? (plateConvergenceAreaRateSum * inverseArea)
                        : 0.0;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double cellExchangeRate =
                    mantleMass > 0.0 ? (std::max(outgoingMassRate, incomingMassRate) / mantleMass) : 0.0;
                workspace.cellMaximumAdvectiveRatePerSecond[cellIndex] = cellExchangeRate;
                localMaximumRate = std::max(localMaximumRate, cellExchangeRate);
            }
            workspace.chunkMaximumAdvectiveRate[chunkIndex] = localMaximumRate;
        });

    double maximumAdvectiveRatePerSecond = 0.0;
    for (const double value : workspace.chunkMaximumAdvectiveRate) {
        maximumAdvectiveRatePerSecond = std::max(maximumAdvectiveRatePerSecond, value);
    }

    const double rawSubsteps = std::ceil((maximumAdvectiveRatePerSecond * durationSeconds) / mantleAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumMantleAdvectionSubsteps)));
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    context.substepCount = substepCount;
    context.substepDurationSeconds = substepDuration;
    context.coarseDurationSeconds = durationSeconds;
    context.hasHorizontalAdvection = (maximumAdvectiveRatePerSecond > 0.0);
    context.useActiveSetLocalTimeStepping = false;
    context.activeAndHaloCellCount = cellCount;
    context.activeEdgeCount = static_cast<std::uint32_t>(edgeCount);

    if (!context.hasHorizontalAdvection) {
        return;
    }

    // Two-level Osher & Sanders (1983) / Berger & Oliger (1984) active-set local time-stepping: classify cells whose
    // local advective Courant number exceeds mantleAdvectionCflNumber on durationSeconds as fine, expand to active
    // edges and 1-ring halo cells, and fall back automatically to the uniform full-planet loop above 80% active.
    if (substepCount > 1U) {
        workspace.cellIsFineFlags.resize(cellCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, context.cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double coarseCourantNumber =
                        workspace.cellMaximumAdvectiveRatePerSecond[cellIndex] * durationSeconds;
                    workspace.cellIsFineFlags[cellIndex] = (coarseCourantNumber > mantleAdvectionCflNumber) ? 1U : 0U;
                }
            });
        const planetColumns::ActiveSetCompactionSummary compaction = planetColumns::buildActiveEdgesAndHaloIndexSets(
            grid, nullptr, workspace.cellIsFineFlags, context.cellChunkSize, context.edgeChunkSize,
            workspace.edgeIsActiveFlags, workspace.cellIsActiveOrHaloFlags, workspace.compactionChunkCounts,
            workspace.compactionChunkOffsets, workspace.activeAndHaloCellIndices, workspace.activeEdgeIndices,
            workQueue);
        context.useActiveSetLocalTimeStepping = compaction.useActiveSet;
        context.activeAndHaloCellCount = compaction.activeAndHaloCellCount;
        context.activeEdgeCount =
            compaction.useActiveSet ? compaction.activeEdgeCount : static_cast<std::uint32_t>(edgeCount);
        if (context.useActiveSetLocalTimeStepping) {
            context.activeCellChunkSize =
                planetColumns::chooseDeterministicColumnChunkSize(workspace.activeAndHaloCellIndices.size());
            context.activeEdgeChunkSize =
                planetColumns::chooseDeterministicEdgeChunkSize(workspace.activeEdgeIndices.size());
            context.activeCellChunkCount = planetColumns::computeDeterministicChunkCount(
                workspace.activeAndHaloCellIndices.size(), context.activeCellChunkSize);
        }
    }

    const bool requiresFluxLimiting =
        (maximumAdvectiveRatePerSecond * substepDuration) > maximumMantleAdvectionSubstepFraction;
    if (requiresFluxLimiting) {
        workspace.cellAdvectionFluxScale.resize(cellCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, context.cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double substepFraction =
                        workspace.cellMaximumAdvectiveRatePerSecond[cellIndex] * substepDuration;
                    workspace.cellAdvectionFluxScale[cellIndex] =
                        substepFraction > maximumMantleAdvectionSubstepFraction
                            ? (maximumMantleAdvectionSubstepFraction / substepFraction)
                            : 1.0;
                }
            });
    }

    const bool useActiveSetLocalTimeStepping = context.useActiveSetLocalTimeStepping;
    const std::uint8_t* edgeActivePointer =
        useActiveSetLocalTimeStepping ? workspace.edgeIsActiveFlags.data() : nullptr;

    workspace.edgeMantleMassExchangeKilograms.resize(edgeCount);
    workspace.edgeAdvectionMassExchangeKilograms.resize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const bool edgeUsesCoarseDuration =
                    useActiveSetLocalTimeStepping && (edgeActivePointer[edgeIndex] == 0U);
                const double edgeDuration = edgeUsesCoarseDuration ? durationSeconds : substepDuration;
                double exchangeScale = 1.0;
                if (requiresFluxLimiting && !edgeUsesCoarseDuration) {
                    const auto& edge = grid.edges[edgeIndex];
                    exchangeScale = std::min(workspace.cellAdvectionFluxScale[edge.firstCellIndex],
                                             workspace.cellAdvectionFluxScale[edge.secondCellIndex]);
                }
                const double mantleExchange =
                    workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] * edgeDuration * exchangeScale;
                const double plateCouetteExchange =
                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex] * edgeDuration * exchangeScale;
                workspace.edgeMantleMassExchangeKilograms[edgeIndex] = mantleExchange;
                workspace.edgeAdvectionMassExchangeKilograms[edgeIndex] = mantleExchange + plateCouetteExchange;
            }
        });
}

} // namespace derivean::simulation::columnMantle::detail
