#include "column-erosion/fn/ApplyCoastalEdgeAbrasionTransfers.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ColumnErosionDetachmentHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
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
                    workspace.cellDonorFelsicFraction[cellIndex] = 0.0;
                    workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] = 0.0;
                    workspace.cellDonorSoilStripRatio[cellIndex] = 0.0;
                    workspace.cellDonorCoverStripRatio[cellIndex] = 0.0;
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
                const double limiter = outgoingMass > maximumDonorMass ? (maximumDonorMass / outgoingMass)
                                                                       : (maximumDonorMass > 0.0 ? 1.0 : 0.0);
                workspace.cellDonorLimiter[cellIndex] = limiter;
                workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] =
                    geometry.totalCrustMassKilograms > 0.0
                        ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
                        : 0.0;
                const double totalLimitedOutgoing = outgoingMass * limiter;
                const double donorSoilMass =
                    (cellIndex < columns.soilRegolithMassKilograms.size() &&
                     columns.soilRegolithMassKilograms[cellIndex] > 0.0)
                        ? std::min(columns.soilRegolithMassKilograms[cellIndex], geometry.silicateMassKilograms)
                        : 0.0;
                const double soilRemovedTotal = std::min(totalLimitedOutgoing, donorSoilMass);
                workspace.cellDonorSoilStripRatio[cellIndex] =
                    (totalLimitedOutgoing > 0.0 && soilRemovedTotal > 0.0)
                        ? std::clamp(soilRemovedTotal / totalLimitedOutgoing, 0.0, 1.0)
                        : 0.0;
                const double postSoilOutgoing = std::max(0.0, totalLimitedOutgoing - soilRemovedTotal);
                const double donorCoverMass = std::min(columns.coarseSiliciclasticMassKilograms[cellIndex] +
                                                           columns.fineSiliciclasticMassKilograms[cellIndex],
                                                       std::max(0.0, geometry.silicateMassKilograms - donorSoilMass));
                workspace.cellDonorCoverStripRatio[cellIndex] =
                    postSoilOutgoing > 0.0 ? std::clamp(donorCoverMass / postSoilOutgoing, 0.0, 1.0) : 0.0;
                const StratifiedSilicateCompositionSplit donorSplit = computeStratifiedSilicateCompositionSplit(
                    geometry.basaltMassKilograms, geometry.felsicMassKilograms, donorSoilMass + donorCoverMass,
                    totalLimitedOutgoing);
                const double totalSplitSilicate = donorSplit.erodedBasaltKilograms + donorSplit.erodedFelsicKilograms;
                workspace.cellDonorFelsicFraction[cellIndex] =
                    totalSplitSilicate > 0.0
                        ? std::clamp(donorSplit.erodedFelsicKilograms / totalSplitSilicate, 0.0, 1.0)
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
                const double limitedMass = std::min(std::abs(rawSignedMass) * limiter, donorSilicate);
                const double fraction = std::clamp(limitedMass / donorSilicate, 0.0, 1.0);
                const double movedFelsic = limitedMass * workspace.cellDonorFelsicFraction[donor];
                const double movedBasalt = std::max(0.0, limitedMass - movedFelsic);
                const double movedSilicate = movedBasalt + movedFelsic;
                const double movedEnergy = movedSilicate * workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[donor];
                const double movedCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[donor] * fraction;
                const double donorSoilStripRatio = workspace.cellDonorSoilStripRatio[donor];
                const double removedSoil = donorSoilStripRatio > 0.0 ? (movedSilicate * donorSoilStripRatio) : 0.0;
                const double remainingSilicate =
                    removedSoil > 0.0 ? std::max(0.0, movedSilicate - removedSoil) : movedSilicate;
                const auto detachment = planetColumns::evaluateEdgeProportionSiliciclasticDetachment(
                    donorBasalt, donorFelsic, columns.coarseSiliciclasticMassKilograms[donor],
                    columns.fineSiliciclasticMassKilograms[donor], workspace.cellDonorCoverStripRatio[donor],
                    remainingSilicate, coastalCoarseSortingEnergyFactor, 0.0);
                const double receiverFine = removedSoil > 0.0 ? (detachment.transportedFineKilograms + removedSoil)
                                                              : detachment.transportedFineKilograms;
                const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
                const auto donorGeometry = evaluateColumnSilicateErosionGeometry(columns, donor, donorArea);
                const double erodedDepth =
                    donorGeometry.silicateDensityKilogramsPerCubicMeter > 0.0
                        ? (movedSilicate / (donorGeometry.silicateDensityKilogramsPerCubicMeter * donorArea))
                        : 0.0;
                workspace.edgeTransfers[edgeIndex] = EdgeErosionTransfer{
                    .directionSign = firstIsDonor ? 1.0 : -1.0,
                    .basaltMassKilograms = movedBasalt,
                    .felsicMassKilograms = movedFelsic,
                    .crustInternalEnergyJoules = movedEnergy,
                    .crustCarbonateCarbonDioxideMassKilograms = movedCarbonate,
                    .donorRemovedCoarseKilograms = detachment.donorRemovedCoarseKilograms,
                    .donorRemovedFineKilograms = detachment.donorRemovedFineKilograms,
                    .receiverAddedCoarseKilograms = detachment.transportedCoarseKilograms,
                    .receiverAddedFineKilograms = receiverFine,
                    .donorRemovedSoilKilograms = removedSoil,
                    .donorErodedRockDepthMeters = erodedDepth,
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
                double deltaBasalt = 0.0;
                double deltaFelsic = 0.0;
                double deltaEnergy = 0.0;
                double deltaCoarse = 0.0;
                double deltaFine = 0.0;
                double deltaSoil = 0.0;
                double deltaCarbonate = 0.0;
                double depositedFreshSediment = 0.0;
                double depositedSedimentVolume = 0.0;
                double erodedRockDepth = 0.0;
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                const std::uint8_t degree = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                    const EdgeErosionTransfer& edgeTransfer = workspace.edgeTransfers[incidentEdges[slot]];
                    if (edgeTransfer.directionSign == 0.0) {
                        continue;
                    }
                    const bool cellIsDonor =
                        (static_cast<double>(incidentSigns[slot]) * edgeTransfer.directionSign) > 0.0;
                    if (cellIsDonor) {
                        deltaBasalt -= edgeTransfer.basaltMassKilograms;
                        deltaFelsic -= edgeTransfer.felsicMassKilograms;
                        deltaEnergy -= edgeTransfer.crustInternalEnergyJoules;
                        deltaCoarse -= edgeTransfer.donorRemovedCoarseKilograms;
                        deltaFine -= edgeTransfer.donorRemovedFineKilograms;
                        deltaSoil -= edgeTransfer.donorRemovedSoilKilograms;
                        deltaCarbonate -= edgeTransfer.crustCarbonateCarbonDioxideMassKilograms;
                        erodedRockDepth += edgeTransfer.donorErodedRockDepthMeters;
                    } else {
                        deltaBasalt += edgeTransfer.basaltMassKilograms;
                        deltaFelsic += edgeTransfer.felsicMassKilograms;
                        deltaEnergy += edgeTransfer.crustInternalEnergyJoules;
                        deltaCoarse += edgeTransfer.receiverAddedCoarseKilograms;
                        deltaFine += edgeTransfer.receiverAddedFineKilograms;
                        deltaCarbonate += edgeTransfer.crustCarbonateCarbonDioxideMassKilograms;
                        depositedFreshSediment += edgeTransfer.receiverAddedCoarseKilograms +
                                                  edgeTransfer.receiverAddedFineKilograms +
                                                  planetColumns::computeStoichiometricCarbonateMassKilograms(
                                                      edgeTransfer.crustCarbonateCarbonDioxideMassKilograms);
                        depositedSedimentVolume += computeDepositedSedimentVolumeCubicMeters(
                            edgeTransfer.receiverAddedCoarseKilograms, edgeTransfer.receiverAddedFineKilograms,
                            edgeTransfer.crustCarbonateCarbonDioxideMassKilograms);
                    }
                }
                workspace.deltaErodedRockDepthMeters[cellIndex] = erodedRockDepth;
                workspace.deltaDepositedSedimentVolumeCubicMeters[cellIndex] = depositedSedimentVolume;
                commitColumnErosionAndLithologyDeltas(columns, cellIndex, deltaBasalt, deltaFelsic, deltaEnergy,
                                                      deltaCoarse, deltaFine, deltaCarbonate, depositedFreshSediment,
                                                      erodedRockDepth, 0.0, deltaSoil);
            }
        });
    return result;
}

} // namespace derivean::simulation::columnErosion::detail
