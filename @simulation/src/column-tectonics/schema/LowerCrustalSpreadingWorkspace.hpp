#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct LowerCrustalSpreadingWorkspace {
    std::vector<double> cellLowerCrustExcessMeters;
    std::vector<double> cellLowerCrustDiffusivitySquareMetersPerSecond;
    std::vector<double> cellEffectiveExcessOrogenMeters;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellReceiverLimiter;
    std::vector<double> edgeSignedRawSpreadMassKilograms;
    std::vector<double> edgeSignedSpreadMassKilograms;
    std::vector<std::uint8_t> chunkHasActiveOrogen;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount) {
        if (cellLowerCrustExcessMeters.size() != cellCount) {
            cellLowerCrustExcessMeters.resize(cellCount);
            cellLowerCrustDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellEffectiveExcessOrogenMeters.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellReceiverLimiter.resize(cellCount);
        }
        if (edgeSignedRawSpreadMassKilograms.size() != edgeCount) {
            edgeSignedRawSpreadMassKilograms.resize(edgeCount);
            edgeSignedSpreadMassKilograms.resize(edgeCount);
        }
        if (chunkHasActiveOrogen.size() != cellChunkCount) {
            chunkHasActiveOrogen.resize(cellChunkCount);
        }
    }
};

} // namespace derivean::simulation::columnTectonics
