#pragma once

#include "column-fracture/schema/RigidPlateCoarseSpace.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture {

void assembleRigidPlateGalerkinChunkedParallel(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const double* basalStiffnessData, const double* edgeSpringData,
                                               const std::int32_t* plateIndexData, RigidPlateCoarseSpace& coarseSpace,
                                               std::uint32_t selectedCount, std::size_t dimension,
                                               core::WorkQueue* workQueue,
                                               std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs);

// Assembles the exact Galerkin coarse operator A_c = Z^T A Z (basal drag + cross-plate spring coupling) with bitwise
// 1T == NT determinism, applies Tikhonov diagonal regularization, and factors it via shared DenseCholeskySolver.
void assembleAndFactorRigidPlateGalerkinSystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                               std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                               RigidPlateCoarseSpace& coarseSpace, std::uint32_t selectedCount,
                                               std::size_t chunkCount, core::WorkQueue* workQueue,
                                               std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs);

} // namespace derivean::simulation::columnFracture
