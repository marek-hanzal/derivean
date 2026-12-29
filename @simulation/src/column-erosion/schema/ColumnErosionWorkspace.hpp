#pragma once

#include "column-erosion/schema/EdgeErosionTransfer.hpp"
#include "column-erosion/schema/FluvialPriorityFloodEntry.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnErosion {

// Reusable thread-local scratch workspace for conservative fluvial, glacial, and coastal surface erosion.
struct ColumnErosionWorkspace {
    std::vector<double> unloadedBedrockElevationMeters;
    std::vector<double> effectiveSurfaceElevationMeters;
    std::vector<double> filledRoutingElevationMeters;
    std::vector<double> minimumDonorPostIncisionElevationMeters;
    std::vector<double> fluvialEffectiveErodibilityMetersPerSecond;
    std::vector<double> fluvialCriticalStreamPowerThresholds;
    std::vector<double> fluvialSurfaceLithologyMultiplier;
    std::vector<double> runoffDischargeCubicMetersPerSecond;
    std::vector<double> glacialIceDischargeCubicMetersPerSecond;
    std::vector<std::uint32_t> downslopeReceiverCellIndices;
    std::vector<double> downslopeCenterDistancesMeters;
    std::vector<std::uint32_t> floodSpillParentCellIndices;
    std::vector<std::uint32_t> floodPopRanks;
    std::vector<std::uint8_t> floodVisitedMask;
    std::vector<std::uint8_t> cellIsLocalTopographicPit;
    std::vector<std::uint32_t> sortedCellIndices;
    std::vector<double> incomingSedimentBasaltKilograms;
    std::vector<double> incomingSedimentFelsicKilograms;
    std::vector<double> incomingSedimentEnergyJoules;
    std::vector<double> incomingSedimentCoarseKilograms;
    std::vector<double> incomingSedimentFineKilograms;
    std::vector<double> incomingSedimentSoilKilograms;
    std::vector<double> incomingSedimentCarbonateKilograms;
    std::vector<double> deltaBasaltKilograms;
    std::vector<double> deltaFelsicKilograms;
    std::vector<double> deltaCrustEnergyJoules;
    std::vector<double> deltaCoarseKilograms;
    std::vector<double> deltaFineKilograms;
    std::vector<double> deltaSoilKilograms;
    std::vector<double> deltaCarbonateKilograms;
    std::vector<double> deltaDepositedFreshSedimentKilograms;
    std::vector<double> deltaDepositedSedimentVolumeCubicMeters;
    std::vector<double> deltaErodedRockDepthMeters;
    std::vector<double> deltaGlacialErosionDepthMeters;
    std::vector<double> evaporitePrecipitationDemandKilograms;
    std::vector<double> cellWetNeighborFraction;
    std::vector<double> cellCoastalPerEdgeExposureFactor;
    std::vector<double> cellLowestAdjacentWetElevationMeters;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellDonorFelsicFraction;
    std::vector<double> cellDonorSpecificEnthalpyJoulesPerKilogram;
    std::vector<double> cellDonorSoilStripRatio;
    std::vector<double> cellDonorCoverStripRatio;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<double> edgeRawRetreatMeters;
    std::vector<EdgeErosionTransfer> edgeTransfers;
    std::vector<std::uint8_t> chunkActiveFlags;
    std::vector<double> chunkTransportedMassKilograms;
    std::vector<double> chunkMaximumRetreatMeters;
    std::vector<std::uint32_t> chunkActiveEdgeCounts;
    std::vector<FluvialPriorityFloodEntry> fluvialPriorityFloodHeap;
    std::vector<std::uint32_t> sinkOverflowVisitedEpoch;
    std::uint32_t currentSinkOverflowEpoch = 0U;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount,
                std::size_t edgeChunkCount) {
        if (unloadedBedrockElevationMeters.size() != cellCount) {
            unloadedBedrockElevationMeters.resize(cellCount);
            effectiveSurfaceElevationMeters.resize(cellCount);
            filledRoutingElevationMeters.resize(cellCount);
            minimumDonorPostIncisionElevationMeters.resize(cellCount);
            fluvialEffectiveErodibilityMetersPerSecond.resize(cellCount);
            fluvialCriticalStreamPowerThresholds.resize(cellCount);
            fluvialSurfaceLithologyMultiplier.resize(cellCount);
            runoffDischargeCubicMetersPerSecond.resize(cellCount);
            glacialIceDischargeCubicMetersPerSecond.resize(cellCount);
            downslopeReceiverCellIndices.resize(cellCount);
            downslopeCenterDistancesMeters.resize(cellCount);
            floodSpillParentCellIndices.resize(cellCount);
            floodPopRanks.resize(cellCount);
            floodVisitedMask.resize(cellCount);
            cellIsLocalTopographicPit.resize(cellCount);
            sortedCellIndices.resize(cellCount);
            incomingSedimentBasaltKilograms.resize(cellCount);
            incomingSedimentFelsicKilograms.resize(cellCount);
            incomingSedimentEnergyJoules.resize(cellCount);
            incomingSedimentCoarseKilograms.resize(cellCount);
            incomingSedimentFineKilograms.resize(cellCount);
            incomingSedimentSoilKilograms.resize(cellCount);
            incomingSedimentCarbonateKilograms.resize(cellCount);
            deltaBasaltKilograms.resize(cellCount);
            deltaFelsicKilograms.resize(cellCount);
            deltaCrustEnergyJoules.resize(cellCount);
            deltaCoarseKilograms.resize(cellCount);
            deltaFineKilograms.resize(cellCount);
            deltaSoilKilograms.resize(cellCount);
            deltaCarbonateKilograms.resize(cellCount);
            deltaDepositedFreshSedimentKilograms.resize(cellCount);
            deltaDepositedSedimentVolumeCubicMeters.resize(cellCount);
            deltaErodedRockDepthMeters.resize(cellCount);
            deltaGlacialErosionDepthMeters.resize(cellCount);
            evaporitePrecipitationDemandKilograms.resize(cellCount);
            cellWetNeighborFraction.resize(cellCount);
            cellCoastalPerEdgeExposureFactor.resize(cellCount);
            cellLowestAdjacentWetElevationMeters.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellDonorFelsicFraction.resize(cellCount);
            cellDonorSpecificEnthalpyJoulesPerKilogram.resize(cellCount);
            cellDonorSoilStripRatio.resize(cellCount);
            cellDonorCoverStripRatio.resize(cellCount);
            sinkOverflowVisitedEpoch.assign(cellCount, 0U);
            currentSinkOverflowEpoch = 0U;
        }
        if (edgeRawSignedMassKilograms.size() != edgeCount) {
            edgeRawSignedMassKilograms.resize(edgeCount);
            edgeRawRetreatMeters.resize(edgeCount);
            edgeTransfers.resize(edgeCount);
        }
        if (chunkActiveFlags.size() != cellChunkCount) {
            chunkActiveFlags.resize(cellChunkCount);
        }
        if (chunkTransportedMassKilograms.size() != edgeChunkCount) {
            chunkTransportedMassKilograms.resize(edgeChunkCount);
            chunkMaximumRetreatMeters.resize(edgeChunkCount);
            chunkActiveEdgeCounts.resize(edgeChunkCount);
        }
    }
};

} // namespace derivean::simulation::columnErosion
