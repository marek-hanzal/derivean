#pragma once

#include "column-aeolian/schema/EdgeAeolianTransfer.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAeolian {

// Reusable thread-local scratch workspace for conservative parallel aeolian topographic transport.
struct ColumnAeolianWorkspace {
    std::vector<double> cellErodibilityFactor;
    std::vector<double> cellSolidCompetence;
    std::vector<double> cellSubaerialExposure;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram;
    std::vector<double> cellDonorSoilStripRatio;
    std::vector<double> cellDonorCoverStripRatio;
    std::vector<double> cellDonorFelsicFraction;
    std::vector<double> cellPreviousRawIsostaticElevationMeters;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<EdgeAeolianTransfer> edgeTransfers;
    std::vector<double> chunkMaximumFluxRatePerSecond;
    std::vector<double> chunkSubaerialSolidAngleSteradians;
    std::vector<double> chunkTotalSolidAngleSteradians;
    std::vector<double> chunkTransportedMassKilograms;
    std::vector<std::uint8_t> cellIsSubaerialExposedFlags;
    std::vector<std::uint8_t> edgeIsActiveSubaerialFlags;
    std::vector<std::uint8_t> cellIsActiveSubaerialOrHaloFlags;
    std::vector<std::uint32_t> activeSubaerialCellIndices;
    std::vector<std::uint32_t> activeSubaerialEdgeIndices;
    std::vector<std::uint32_t> compactionChunkCounts;
    std::vector<std::uint32_t> compactionChunkOffsets;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(cellErodibilityFactor, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSolidCompetence, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSubaerialExposure, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorLimiter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorSoilStripRatio, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorCoverStripRatio, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDonorFelsicFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellPreviousRawIsostaticElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(edgeRawSignedMassKilograms, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(cellIsSubaerialExposedFlags, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(edgeIsActiveSubaerialFlags, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(cellIsActiveSubaerialOrHaloFlags, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(activeSubaerialCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(activeSubaerialEdgeIndices, minimumEdgeCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(cellErodibilityFactor);
        scratchMemory::returnPooledVector(cellSolidCompetence);
        scratchMemory::returnPooledVector(cellSubaerialExposure);
        scratchMemory::returnPooledVector(cellDonorLimiter);
        scratchMemory::returnPooledVector(cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram);
        scratchMemory::returnPooledVector(cellDonorSoilStripRatio);
        scratchMemory::returnPooledVector(cellDonorCoverStripRatio);
        scratchMemory::returnPooledVector(cellDonorFelsicFraction);
        scratchMemory::returnPooledVector(cellPreviousRawIsostaticElevationMeters);
        scratchMemory::returnPooledVector(edgeRawSignedMassKilograms);
        scratchMemory::returnPooledVector(cellIsSubaerialExposedFlags);
        scratchMemory::returnPooledVector(edgeIsActiveSubaerialFlags);
        scratchMemory::returnPooledVector(cellIsActiveSubaerialOrHaloFlags);
        scratchMemory::returnPooledVector(activeSubaerialCellIndices);
        scratchMemory::returnPooledVector(activeSubaerialEdgeIndices);
    }
};

} // namespace derivean::simulation::columnAeolian
