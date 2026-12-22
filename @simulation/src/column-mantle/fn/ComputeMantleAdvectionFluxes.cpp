#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

void computeMantleAdvectionEdgeFluxesAndReturnMass(const planetColumns::PlanetColumns& columns,
                                                   std::span<const core::Vector3Double> mantleVelocityVectors,
                                                   double durationSeconds, MantleAdvectionContext& context,
                                                   MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.edgeMantleFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgePlateFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgeAdvectionMassRateKilogramsPerSecond.resize(edgeCount);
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
                const double plateNormalVelocity =
                    0.5 * (core::computeDotProduct(workspace.plateVelocityVectorsMetersPerSecond[first],
                                                   edge.outwardTangentFromFirst) -
                           core::computeDotProduct(workspace.plateVelocityVectorsMetersPerSecond[second],
                                                   edge.outwardTangentFromSecond));
                const double advectionNormalVelocity =
                    mantleNormalVelocity + upperChannelCouettePlateEntrainmentFraction * plateNormalVelocity;
                const double advectionAreaFlux = advectionNormalVelocity * edge.edgeLengthMeters;
                const std::uint32_t donorCell = (advectionAreaFlux >= 0.0) ? first : second;
                const double donorArea = std::max(grid.cellAreasSquareMeters[donorCell], 1.0);

                workspace.edgeMantleFluxSquareMetersPerSecond[edgeIndex] = mantleNormalVelocity * edge.edgeLengthMeters;
                workspace.edgePlateFluxSquareMetersPerSecond[edgeIndex] = plateNormalVelocity * edge.edgeLengthMeters;
                const bool bothEndpointsHaveMantleMass =
                    (columns.mantleMassKilograms[first] > 0.0) && (columns.mantleMassKilograms[second] > 0.0);
                workspace.edgeAdvectionMassRateKilogramsPerSecond[edgeIndex] =
                    bothEndpointsHaveMantleMass
                        ? (context.upperChannelEnergyFraction * (columns.mantleMassKilograms[donorCell] / donorArea) *
                           advectionAreaFlux)
                        : 0.0;
            }
        });

    workspace.cellMantleDivergencePerSecond.resize(cellCount);
    workspace.cellPlateDivergencePerSecond.resize(cellCount);
    workspace.cellMaximumAdvectiveRatePerSecond.resize(cellCount);
    workspace.chunkMaximumAdvectiveRate.resize(context.cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double mantleFluxSum = 0.0;
                double plateFluxSum = 0.0;
                double outgoingMassRate = 0.0;
                double incomingMassRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    mantleFluxSum += sign * workspace.edgeMantleFluxSquareMetersPerSecond[edgeIndex];
                    plateFluxSum += sign * workspace.edgePlateFluxSquareMetersPerSecond[edgeIndex];
                    const double signedMassRate = sign * workspace.edgeAdvectionMassRateKilogramsPerSecond[edgeIndex];
                    if (signedMassRate > 0.0) {
                        outgoingMassRate += signedMassRate;
                    } else {
                        incomingMassRate += -signedMassRate;
                    }
                }
                workspace.cellMantleDivergencePerSecond[cellIndex] = mantleFluxSum * inverseArea;
                workspace.cellPlateDivergencePerSecond[cellIndex] = plateFluxSum * inverseArea;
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
    context.hasHorizontalAdvection = (maximumAdvectiveRatePerSecond > 0.0);
    context.downwellingMassSumKilograms = 0.0;

    if (!context.hasHorizontalAdvection) {
        return;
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

    workspace.edgeMassExchangeKilograms.resize(edgeCount);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                double exchangeScale = 1.0;
                if (requiresFluxLimiting) {
                    const auto& edge = grid.edges[edgeIndex];
                    exchangeScale = std::min(workspace.cellAdvectionFluxScale[edge.firstCellIndex],
                                             workspace.cellAdvectionFluxScale[edge.secondCellIndex]);
                }
                workspace.edgeMassExchangeKilograms[edgeIndex] =
                    workspace.edgeAdvectionMassRateKilogramsPerSecond[edgeIndex] * substepDuration * exchangeScale;
            }
        });

    workspace.cellVerticalReturnMassKilograms.resize(cellCount);
    workspace.chunkDownwellingMassSums.resize(context.cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDownwellingMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double netHorizontalOutflowMass = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    netHorizontalOutflowMass += sign * workspace.edgeMassExchangeKilograms[edgeIndex];
                }
                workspace.cellVerticalReturnMassKilograms[cellIndex] = netHorizontalOutflowMass;
                if (netHorizontalOutflowMass < 0.0) {
                    world::accumulate(localDownwellingMass, -netHorizontalOutflowMass);
                }
            }
            workspace.chunkDownwellingMassSums[chunkIndex] = world::combined(localDownwellingMass);
        });
    context.downwellingMassSumKilograms =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkDownwellingMassSums);
}

void applyMantleHorizontalAdvectionSubstep(planetColumns::PlanetColumns& columns, const MantleAdvectionContext& context,
                                           MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    double returnSpecificEnthalpyJoulesPerKilogram = context.meanSpecificEnthalpyJoulesPerKilogram;
    if (context.downwellingMassSumKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, context.cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDownwellingEnthalpyAnomaly{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double verticalReturnMass = workspace.cellVerticalReturnMassKilograms[cellIndex];
                    if (verticalReturnMass < 0.0) {
                        world::accumulate(localDownwellingEnthalpyAnomaly,
                                          (-verticalReturnMass) *
                                              (workspace.specificEnthalpyJoulesPerKilogram[cellIndex] -
                                               context.meanSpecificEnthalpyJoulesPerKilogram));
                    }
                }
                workspace.chunkDownwellingEnthalpyAnomalySums[chunkIndex] =
                    world::combined(localDownwellingEnthalpyAnomaly);
            });
        returnSpecificEnthalpyJoulesPerKilogram =
            context.meanSpecificEnthalpyJoulesPerKilogram +
            (planetColumns::sumDeterministicChunkTotals(workspace.chunkDownwellingEnthalpyAnomalySums) /
             context.downwellingMassSumKilograms);
    }

    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double massExchange = workspace.edgeMassExchangeKilograms[edgeIndex];
                const std::uint32_t upwindCell = (massExchange >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                workspace.edgeEnergyFluxJoules[edgeIndex] =
                    massExchange *
                    (workspace.specificEnthalpyJoulesPerKilogram[upwindCell] - returnSpecificEnthalpyJoulesPerKilogram);
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double energyDelta =
                    gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex);
                const double verticalReturnMass = workspace.cellVerticalReturnMassKilograms[cellIndex];
                if (verticalReturnMass < 0.0) {
                    energyDelta -= (-verticalReturnMass) * (workspace.specificEnthalpyJoulesPerKilogram[cellIndex] -
                                                            returnSpecificEnthalpyJoulesPerKilogram);
                }
                const double updatedEnergy = columns.mantleInternalEnergyJoules[cellIndex] + energyDelta;
                columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                workspace.specificEnthalpyJoulesPerKilogram[cellIndex] =
                    mantleMass > 0.0 ? (updatedEnergy / mantleMass) : 0.0;
            }
        });
}

} // namespace derivean::simulation::columnMantle::detail
