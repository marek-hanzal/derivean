#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

void computeMantleAdvectionAndOverturningMassFluxes(const planetColumns::PlanetColumns& columns,
                                                    std::span<const core::Vector3Double> mantleVelocityVectors,
                                                    double convectionDepthMeters, double durationSeconds,
                                                    MantleAdvectionContext& context,
                                                    MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.edgeMantleFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgePlateFluxSquareMetersPerSecond.resize(edgeCount);
    workspace.edgeMantleMassRateKilogramsPerSecond.resize(edgeCount);
    workspace.edgePlateCouetteMassRateKilogramsPerSecond.resize(edgeCount);
    workspace.edgeSlabReturnMassRateKilogramsPerSecond.resize(edgeCount);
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
                const double mantleAreaFlux = mantleNormalVelocity * edge.edgeLengthMeters;
                const double plateAreaFlux = plateNormalVelocity * edge.edgeLengthMeters;
                const double plateCouetteAreaFlux = upperChannelCouettePlateEntrainmentFraction * plateAreaFlux;

                workspace.edgeMantleFluxSquareMetersPerSecond[edgeIndex] = mantleAreaFlux;
                workspace.edgePlateFluxSquareMetersPerSecond[edgeIndex] = plateAreaFlux;

                const bool bothEndpointsHaveMantleMass =
                    (columns.mantleMassKilograms[first] > 0.0) && (columns.mantleMassKilograms[second] > 0.0);
                if (!bothEndpointsHaveMantleMass) {
                    workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] = 0.0;
                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex] = 0.0;
                    workspace.edgeSlabReturnMassRateKilogramsPerSecond[edgeIndex] = 0.0;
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

                // Locally conservative plate-driven subducting slab return-flow mass rate: carries cold slab cooling
                // into convergent trenches (div v_p < 0 with slabLoad > 0) and returns displaced heat along the feeding
                // plate edges via exact divergence-theorem edge fluxes (exact 0.0 J where v_p == 0 or slabLoad == 0).
                double slabReturnMassRate = 0.0;
                if (plateAreaFlux != 0.0 && context.effectiveConvectionExcessKelvin > 0.0) {
                    const std::uint32_t slabDownwindCell = (plateAreaFlux >= 0.0) ? second : first;
                    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[slabDownwindCell];
                    if (slabLoad > 0.0) {
                        const double felsicRatio =
                            columns.felsicThicknessMeters[slabDownwindCell] / continentalBlanketingHalfThicknessMeters;
                        const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);
                        const double lithosphereChannelRatio =
                            std::clamp(columns.lithosphereThicknessMeters[slabDownwindCell] /
                                           std::max(convectionDepthMeters, 1000.0),
                                       0.01, 0.5);
                        const double slabSubductionWeight = slabLoad / (slabLoad + 1.0e6);
                        const double slabMeanDeficitKelvin =
                            0.5 * std::max(0.0, columns.mantleTemperatureKelvin[slabDownwindCell] -
                                                    columns.surfaceTemperatureKelvin[slabDownwindCell]);
                        const double thermalContrastRatio = std::clamp(
                            slabMeanDeficitKelvin / std::max(context.effectiveConvectionExcessKelvin, 10.0), 0.5, 6.0);
                        const double downwindArea = std::max(grid.cellAreasSquareMeters[slabDownwindCell], 1.0);
                        slabReturnMassRate = context.upperChannelEnergyFraction *
                                             (columns.mantleMassKilograms[slabDownwindCell] / downwindArea) *
                                             plateAreaFlux * lithosphereChannelRatio * slabSubductionWeight *
                                             thermalContrastRatio * (1.0 - blanketingFactor);
                    }
                }
                workspace.edgeSlabReturnMassRateKilogramsPerSecond[edgeIndex] = slabReturnMassRate;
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
                    const double combinedMassRate = workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] +
                                                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex];
                    const double signedMassRate = sign * combinedMassRate;
                    if (signedMassRate > 0.0) {
                        outgoingMassRate += signedMassRate;
                    } else {
                        incomingMassRate += -signedMassRate;
                    }
                    const double slabRateMagnitude =
                        std::abs(workspace.edgeSlabReturnMassRateKilogramsPerSecond[edgeIndex]);
                    outgoingMassRate += slabRateMagnitude;
                    incomingMassRate += slabRateMagnitude;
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

    workspace.edgeMantleMassExchangeKilograms.resize(edgeCount);
    workspace.edgeAdvectionMassExchangeKilograms.resize(edgeCount);
    workspace.edgeSlabReturnMassExchangeKilograms.resize(edgeCount);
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
                const double mantleExchange =
                    workspace.edgeMantleMassRateKilogramsPerSecond[edgeIndex] * substepDuration * exchangeScale;
                const double plateCouetteExchange =
                    workspace.edgePlateCouetteMassRateKilogramsPerSecond[edgeIndex] * substepDuration * exchangeScale;
                const double slabReturnExchange =
                    workspace.edgeSlabReturnMassRateKilogramsPerSecond[edgeIndex] * substepDuration * exchangeScale;
                workspace.edgeMantleMassExchangeKilograms[edgeIndex] = mantleExchange;
                workspace.edgeAdvectionMassExchangeKilograms[edgeIndex] = mantleExchange + plateCouetteExchange;
                workspace.edgeSlabReturnMassExchangeKilograms[edgeIndex] = slabReturnExchange;
            }
        });
}

} // namespace derivean::simulation::columnMantle::detail
