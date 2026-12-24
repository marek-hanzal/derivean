#include "column-erosion/fn/ApplyCoastalEdgeAbrasionTransfers.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

CoastalAbrasionStepResult applyCoastalEdgeAbrasionTransfers(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::size_t cellChunkSize, std::size_t edgeChunkSize, ColumnErosionWorkspace& workspace,
    core::WorkQueue* workQueue) {
    CoastalAbrasionStepResult result{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();

    // 1. Per-cell donor positivity limiter (500 m bedrock floor, shelf-elevation floor, and <= 12% substep cap).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                double outgoingMass = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                              workspace.edgeRawSignedMassKilograms[edgeIndex];
                    if (signedMass > 0.0) {
                        outgoingMass += signedMass;
                    }
                }
                if (!(outgoingMass > 0.0)) {
                    workspace.cellDonorLimiter[cellIndex] = 0.0;
                    workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] = 0.0;
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const auto geometry = evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
                const double lowestWet = workspace.cellLowestAdjacentWetElevationMeters[cellIndex];
                const double dropAllowance =
                    std::isfinite(lowestWet) ? std::max(0.0, columns.elevationMeters[cellIndex] - lowestWet) : 0.0;
                const double elevationBoundMass = geometry.airyBuoyancyFactor > 0.0
                                                      ? ((dropAllowance / geometry.airyBuoyancyFactor) *
                                                         geometry.silicateDensityKilogramsPerCubicMeter * cellArea)
                                                      : 0.0;
                const double maximumDonorMass =
                    std::min({maximumCoastalDonorCrustFractionPerSubstep * geometry.silicateMassKilograms,
                              geometry.erodibleSilicateMassKilograms, elevationBoundMass});
                workspace.cellDonorLimiter[cellIndex] = outgoingMass > maximumDonorMass
                                                            ? (maximumDonorMass / outgoingMass)
                                                            : (maximumDonorMass > 0.0 ? 1.0 : 0.0);
                workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] =
                    geometry.totalCrustMassKilograms > 0.0
                        ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
                        : 0.0;
            }
        });

    // 2. Finalize antisymmetric EdgeErosionTransfer records and deterministic chunk summaries.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            world::CompensatedSum chunkMassSum{};
            double chunkMaximumRetreat = 0.0;
            std::uint32_t chunkActiveEdges = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double rawSignedMass = workspace.edgeRawSignedMassKilograms[edgeIndex];
                if (rawSignedMass == 0.0) {
                    workspace.edgeTransfers[edgeIndex] = EdgeErosionTransfer{};
                    continue;
                }
                const auto& metrics = edgeMetricsPointer[edgeIndex];
                const bool firstIsDonor = rawSignedMass > 0.0;
                const std::uint32_t donor = firstIsDonor ? metrics.firstCellIndex : metrics.secondCellIndex;
                const double limiter = workspace.cellDonorLimiter[donor];
                const double donorBasalt = columns.basaltMassKilograms[donor];
                const double donorFelsic = columns.felsicMassKilograms[donor];
                const double donorSilicate = donorBasalt + donorFelsic;
                if (!(limiter > 0.0) || !(donorSilicate > 0.0)) {
                    workspace.edgeTransfers[edgeIndex] = EdgeErosionTransfer{};
                    continue;
                }
                const double limitedMass = std::abs(rawSignedMass) * limiter;
                const double fraction = std::clamp(limitedMass / donorSilicate, 0.0, 1.0);
                const double movedBasalt = donorBasalt * fraction;
                const double movedFelsic = donorFelsic * fraction;
                const double movedSilicate = movedBasalt + movedFelsic;
                const double movedEnergy = movedSilicate * workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[donor];
                const double sign = firstIsDonor ? 1.0 : -1.0;
                workspace.edgeTransfers[edgeIndex] = EdgeErosionTransfer{
                    .basaltMassKilograms = sign * movedBasalt,
                    .felsicMassKilograms = sign * movedFelsic,
                    .crustInternalEnergyJoules = sign * movedEnergy,
                };
                world::accumulate(chunkMassSum, movedSilicate);
                chunkMaximumRetreat =
                    std::max(chunkMaximumRetreat, workspace.edgeRawRetreatMeters[edgeIndex] * limiter);
                ++chunkActiveEdges;
            }
            workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkMassSum);
            workspace.chunkMaximumRetreatMeters[chunkIndex] = chunkMaximumRetreat;
            workspace.chunkActiveEdgeCounts[chunkIndex] = chunkActiveEdges;
        });

    result.transportedCrustMassKilograms =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms);
    for (std::size_t chunkIndex = 0U; chunkIndex < workspace.chunkMaximumRetreatMeters.size(); ++chunkIndex) {
        result.maximumCoastalRetreatMeters =
            std::max(result.maximumCoastalRetreatMeters, workspace.chunkMaximumRetreatMeters[chunkIndex]);
        result.activeCoastalEdgeCount += workspace.chunkActiveEdgeCounts[chunkIndex];
    }
    if (!(result.transportedCrustMassKilograms > 0.0)) {
        return result;
    }

    // 3. Zero-scatter parallel gather in exact grid.cellIncidentEdgeIndices order (1T == NT bitwise identical).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                EdgeErosionTransfer netCellDelta{};
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                const std::uint8_t degree = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                    const double incomingSign = -static_cast<double>(incidentSigns[slot]);
                    const EdgeErosionTransfer& edgeTransfer = workspace.edgeTransfers[incidentEdges[slot]];
                    netCellDelta.basaltMassKilograms += incomingSign * edgeTransfer.basaltMassKilograms;
                    netCellDelta.felsicMassKilograms += incomingSign * edgeTransfer.felsicMassKilograms;
                    netCellDelta.crustInternalEnergyJoules += incomingSign * edgeTransfer.crustInternalEnergyJoules;
                }
                commitColumnErosionDeltasAndRefreshThermodynamics(columns, cellIndex, netCellDelta.basaltMassKilograms,
                                                                  netCellDelta.felsicMassKilograms,
                                                                  netCellDelta.crustInternalEnergyJoules);
            }
        });
    return result;
}

} // namespace derivean::simulation::columnErosion::detail
