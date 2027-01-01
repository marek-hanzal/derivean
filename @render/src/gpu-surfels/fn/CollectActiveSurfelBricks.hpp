#pragma once

#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::gpuSurfels {

// Projects the O(1)-maintained dense active Band A Sparse SDF brick list into GPU surfel cull metadata (eliminating
// full 131k-slot ring scans!), and optionally emits a full set of scatter jobs on cold start or cancelled submission.
inline void collectActiveSurfelBricks(const terrain::sparseSdf::SparseSdfBrickPoolState& brickPoolState,
                                      std::vector<GpuSurfelBrickMetadata>& activeBricksOut,
                                      std::vector<terrain::sparseSdf::SparseSdfBrickBakeJob>* fullScatterJobsOut) {
    activeBricksOut.clear();
    if (fullScatterJobsOut != nullptr) {
        fullScatterJobsOut->clear();
    }
    if (!brickPoolState.initialized || brickPoolState.activeBricks.empty()) {
        return;
    }
    activeBricksOut.reserve(brickPoolState.activeBricks.size());
    if (fullScatterJobsOut != nullptr) {
        fullScatterJobsOut->reserve(brickPoolState.activeBricks.size());
    }

    for (const terrain::sparseSdf::ActiveSparseSdfBrickRecord& record : brickPoolState.activeBricks) {
        const float brickEdgeMeters = record.brickEdgeMeters;
        activeBricksOut.push_back(GpuSurfelBrickMetadata{
            .brickOriginChartAndEdgeMeters = {static_cast<float>(record.brickCoordinate.x) * brickEdgeMeters,
                                              static_cast<float>(record.brickCoordinate.y) * brickEdgeMeters,
                                              static_cast<float>(record.brickCoordinate.z) * brickEdgeMeters,
                                              brickEdgeMeters},
            .slotAndRingMetadata = {record.slotIndex, record.ringIndex, 0U, 1U},
        });
        if (fullScatterJobsOut != nullptr) {
            const auto& ring = brickPoolState.rings[record.ringIndex];
            const std::uint32_t zSliceOffset = record.ringIndex * terrain::sparseSdf::sparseSdfIndirectionZSliceStride;
            fullScatterJobsOut->push_back(terrain::sparseSdf::SparseSdfBrickBakeJob{
                .brickOriginAndRing = {record.brickCoordinate.x, record.brickCoordinate.y, record.brickCoordinate.z,
                                       static_cast<std::int32_t>(record.ringIndex)},
                .atlasSlotAndFlags = {record.slotIndex, ring.horizontalDimension, ring.verticalDimension, zSliceOffset},
            });
        }
    }
}

} // namespace derivean::render::gpuSurfels
