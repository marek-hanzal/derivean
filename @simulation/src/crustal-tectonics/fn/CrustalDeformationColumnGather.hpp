#pragma once

#include "crustal-tectonics/fn/CrustalDeformationSurfaceTable.hpp"
#include "matter/schema/CompensatedSum.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

inline constexpr std::size_t crustalDeformationColumnChunkSize = 640U;

struct ColumnDonorTransferFactor {
    double scaleFactor = 1.0;
    double scaleOverVolume = 0.0;
    double totalMassKilograms = 0.0;
    double currentEnergyJoules = 0.0;
    double currentVolumeCubicMeters = 0.0;
};

struct CrustalDeformationGatherInputs {
    std::uint32_t columnCount = 0U;
    std::size_t speciesCount = 0U;
    double courantCap = 0.0;
    const double* plannedEdgeVolumes = nullptr;
    const double* currentSpeciesMasses = nullptr;
    double* nextSpeciesMasses = nullptr;
    const ColumnDonorTransferFactor* donorFactors = nullptr;
    const double* currentRadii = nullptr;
    const double* inverseSurfaceAreas = nullptr;
    const std::uint8_t* neighborCounts = nullptr;
    const ColumnIncidentCrustalEdge* columnIncidentEdges = nullptr;
    double* nextSurfaceEnergies = nullptr;
    double* nextVolumes = nullptr;
    double* nextRadii = nullptr;
    double* nextTotalMasses = nullptr;
};

// Executes Pass 3 lock-free column-gather in canonical Voronoi slot order (0..neighborCount-1) with compile-time
// species unrolling for 1..6 active species and fixed-chunk compensated reductions (1T == NT bitwise identical).
void runCrustalDeformationColumnGatherPass(const CrustalDeformationGatherInputs& inputs,
                                           std::vector<world::CompensatedSum>& chunkTransferredMasses,
                                           std::vector<world::CompensatedSum>& chunkClippedVolumes,
                                           std::vector<std::uint8_t>& chunkAnyTransfers,
                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
