#pragma once

#include "column-erosion/schema/EdgeErosionTransfer.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnErosion {

// Reusable thread-local scratch workspace for conservative fluvial and coastal surface erosion.
struct ColumnErosionWorkspace {
    std::vector<double> unloadedBedrockElevationMeters;
    std::vector<double> effectiveSurfaceElevationMeters;
    std::vector<double> netRunoffSurplusMetersPerSecond;
    std::vector<double> fluvialEffectiveErodibilityMetersPerSecond;
    std::vector<double> catchmentAreaSquareMeters;
    std::vector<double> runoffDischargeCubicMetersPerSecond;
    std::vector<std::uint32_t> downslopeReceiverCellIndices;
    std::vector<double> downslopeCenterDistancesMeters;
    std::vector<std::uint32_t> sortedCellIndices;
    std::vector<double> incomingSedimentBasaltKilograms;
    std::vector<double> incomingSedimentFelsicKilograms;
    std::vector<double> incomingSedimentEnergyJoules;
    std::vector<double> deltaBasaltKilograms;
    std::vector<double> deltaFelsicKilograms;
    std::vector<double> deltaCrustEnergyJoules;
    std::vector<double> cellWetNeighborFraction;
    std::vector<double> cellLowestAdjacentWetElevationMeters;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellDonorSpecificEnthalpyJoulesPerKilogram;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<double> edgeRawRetreatMeters;
    std::vector<EdgeErosionTransfer> edgeTransfers;
    std::vector<std::uint8_t> chunkActiveFlags;
    std::vector<double> chunkTransportedMassKilograms;
    std::vector<double> chunkMaximumRetreatMeters;
    std::vector<std::uint32_t> chunkActiveEdgeCounts;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount,
                std::size_t edgeChunkCount) {
        if (unloadedBedrockElevationMeters.size() != cellCount) {
            unloadedBedrockElevationMeters.resize(cellCount);
            effectiveSurfaceElevationMeters.resize(cellCount);
            netRunoffSurplusMetersPerSecond.resize(cellCount);
            fluvialEffectiveErodibilityMetersPerSecond.resize(cellCount);
            catchmentAreaSquareMeters.resize(cellCount);
            runoffDischargeCubicMetersPerSecond.resize(cellCount);
            downslopeReceiverCellIndices.resize(cellCount);
            downslopeCenterDistancesMeters.resize(cellCount);
            sortedCellIndices.resize(cellCount);
            incomingSedimentBasaltKilograms.resize(cellCount);
            incomingSedimentFelsicKilograms.resize(cellCount);
            incomingSedimentEnergyJoules.resize(cellCount);
            deltaBasaltKilograms.resize(cellCount);
            deltaFelsicKilograms.resize(cellCount);
            deltaCrustEnergyJoules.resize(cellCount);
            cellWetNeighborFraction.resize(cellCount);
            cellLowestAdjacentWetElevationMeters.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellDonorSpecificEnthalpyJoulesPerKilogram.resize(cellCount);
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
