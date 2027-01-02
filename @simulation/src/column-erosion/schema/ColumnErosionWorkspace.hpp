#pragma once

#include "column-erosion/schema/EdgeErosionTransfer.hpp"
#include "column-erosion/schema/FluvialPriorityFloodEntry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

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
    std::vector<FluvialPriorityFloodEntry> fluvialPriorityFloodPitQueue;
    std::vector<std::uint32_t> sinkOverflowVisitedEpoch;
    std::uint32_t currentSinkOverflowEpoch = 0U;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(unloadedBedrockElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(effectiveSurfaceElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(filledRoutingElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(minimumDonorPostIncisionElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(fluvialEffectiveErodibilityMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(fluvialCriticalStreamPowerThresholds, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(fluvialSurfaceLithologyMultiplier, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(runoffDischargeCubicMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(glacialIceDischargeCubicMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(downslopeReceiverCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(downslopeCenterDistancesMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(floodSpillParentCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(floodPopRanks, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(floodVisitedMask, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellIsLocalTopographicPit, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(sortedCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentBasaltKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentFelsicKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentEnergyJoules, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentCoarseKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentFineKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentSoilKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(incomingSedimentCarbonateKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaBasaltKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaFelsicKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaCrustEnergyJoules, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaCoarseKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaFineKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaSoilKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaCarbonateKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaDepositedFreshSedimentKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaDepositedSedimentVolumeCubicMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaErodedRockDepthMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(deltaGlacialErosionDepthMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(evaporitePrecipitationDemandKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellWetNeighborFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellCoastalPerEdgeExposureFactor, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLowestAdjacentWetElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorLimiter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorFelsicFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorSpecificEnthalpyJoulesPerKilogram, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorSoilStripRatio, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorCoverStripRatio, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(sinkOverflowVisitedEpoch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(edgeRawSignedMassKilograms, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeRawRetreatMeters, minimumEdgeCapacity);
        currentSinkOverflowEpoch = 0U;
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(unloadedBedrockElevationMeters);
        scratchMemory::returnPooledVector(effectiveSurfaceElevationMeters);
        scratchMemory::returnPooledVector(filledRoutingElevationMeters);
        scratchMemory::returnPooledVector(minimumDonorPostIncisionElevationMeters);
        scratchMemory::returnPooledVector(fluvialEffectiveErodibilityMetersPerSecond);
        scratchMemory::returnPooledVector(fluvialCriticalStreamPowerThresholds);
        scratchMemory::returnPooledVector(fluvialSurfaceLithologyMultiplier);
        scratchMemory::returnPooledVector(runoffDischargeCubicMetersPerSecond);
        scratchMemory::returnPooledVector(glacialIceDischargeCubicMetersPerSecond);
        scratchMemory::returnPooledVector(downslopeReceiverCellIndices);
        scratchMemory::returnPooledVector(downslopeCenterDistancesMeters);
        scratchMemory::returnPooledVector(floodSpillParentCellIndices);
        scratchMemory::returnPooledVector(floodPopRanks);
        scratchMemory::returnPooledVector(floodVisitedMask);
        scratchMemory::returnPooledVector(cellIsLocalTopographicPit);
        scratchMemory::returnPooledVector(sortedCellIndices);
        scratchMemory::returnPooledVector(incomingSedimentBasaltKilograms);
        scratchMemory::returnPooledVector(incomingSedimentFelsicKilograms);
        scratchMemory::returnPooledVector(incomingSedimentEnergyJoules);
        scratchMemory::returnPooledVector(incomingSedimentCoarseKilograms);
        scratchMemory::returnPooledVector(incomingSedimentFineKilograms);
        scratchMemory::returnPooledVector(incomingSedimentSoilKilograms);
        scratchMemory::returnPooledVector(incomingSedimentCarbonateKilograms);
        scratchMemory::returnPooledVector(deltaBasaltKilograms);
        scratchMemory::returnPooledVector(deltaFelsicKilograms);
        scratchMemory::returnPooledVector(deltaCrustEnergyJoules);
        scratchMemory::returnPooledVector(deltaCoarseKilograms);
        scratchMemory::returnPooledVector(deltaFineKilograms);
        scratchMemory::returnPooledVector(deltaSoilKilograms);
        scratchMemory::returnPooledVector(deltaCarbonateKilograms);
        scratchMemory::returnPooledVector(deltaDepositedFreshSedimentKilograms);
        scratchMemory::returnPooledVector(deltaDepositedSedimentVolumeCubicMeters);
        scratchMemory::returnPooledVector(deltaErodedRockDepthMeters);
        scratchMemory::returnPooledVector(deltaGlacialErosionDepthMeters);
        scratchMemory::returnPooledVector(evaporitePrecipitationDemandKilograms);
        scratchMemory::returnPooledVector(cellWetNeighborFraction);
        scratchMemory::returnPooledVector(cellCoastalPerEdgeExposureFactor);
        scratchMemory::returnPooledVector(cellLowestAdjacentWetElevationMeters);
        scratchMemory::returnPooledVector(cellDonorLimiter);
        scratchMemory::returnPooledVector(cellDonorFelsicFraction);
        scratchMemory::returnPooledVector(cellDonorSpecificEnthalpyJoulesPerKilogram);
        scratchMemory::returnPooledVector(cellDonorSoilStripRatio);
        scratchMemory::returnPooledVector(cellDonorCoverStripRatio);
        scratchMemory::returnPooledVector(sinkOverflowVisitedEpoch);
        scratchMemory::returnPooledVector(edgeRawSignedMassKilograms);
        scratchMemory::returnPooledVector(edgeRawRetreatMeters);
        currentSinkOverflowEpoch = 0U;
    }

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
