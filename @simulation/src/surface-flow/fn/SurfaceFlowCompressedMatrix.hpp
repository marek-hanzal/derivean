#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow::detail {

void sortCompressedRowEntries(std::uint32_t* neighborCells, double* neighborWeights, std::size_t count) noexcept;

void ensureCachedCompressedTopology(const SurfaceFlowGraph& graph, SurfaceFlowWorkspace& workspace,
                                    core::WorkQueue* workQueue);

[[nodiscard]] double sumSurfaceFlowChunkPartials(std::span<const double> chunkPartials) noexcept;

void ensurePreparedCompressedMatrix(const SurfaceFlowGraph& graph, std::span<const double> edgeWeights,
                                    SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] double multiplyCompressedSystemMatrixAndDot(
    std::span<const double> diagonalEntries, std::span<const std::size_t> rowOffsets,
    std::span<const std::uint32_t> neighborCells, std::span<const double> neighborWeights,
    std::span<const double> inputVector, std::span<double> outputVector, std::vector<double>* chunkPartials,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::surfaceFlow::detail
