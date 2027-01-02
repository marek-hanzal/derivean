// Algebraic rigid-plate 3-DOF Euler-pole coarse subspace preconditioner for spherical thin-viscous-sheet and membrane
// PCG solvers (Nicolaides 1987; Vanek, Mandel & Brezina 1996; Stadler et al. 2010): partitions intact tectonic plates
// into connected rigid-body aggregates, assembles the exact Galerkin coarse operator A_c = Z^T A Z, factors via shared
// DenseCholeskySolver, and applies the strictly SPD two-level additive correction Z A_c^-1 Z^T with 1T == NT parity.
#pragma once

#include "column-fracture/schema/RigidPlateCoarseSpace.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture {

// Deterministically partitions intact tectonic plates & stiff cratonic blocks into <= plateCountCap coarse rigid-body
// aggregates and builds the exact Galerkin coarse matrix A_c = Z^T A Z (with Cholesky factor) for two-level PCG.
void buildRigidPlateCoarseSpace(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace,
                                std::size_t chunkCount, bool bisectOversizedPlates = true,
                                std::uint32_t plateCountCap = RigidPlateCoarseSpace::maximumCoarsePlateCount,
                                core::WorkQueue* workQueue = nullptr, bool skipWhenSinglePlate = false,
                                std::span<const std::uint32_t> compactNeighborIndices = {},
                                std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs = {});

// Reduces pre-accumulated per-chunk coarse torques deterministically across thread counts in stride-1 contiguous order,
// solves y = A_c^-1 (Z^T residual) into coarseSpace.coarseEulerVector, and returns <Z^T residual, y> >= 0.
[[nodiscard]] double finalizeCoarseRigidPlateCorrectionFromChunks(RigidPlateCoarseSpace& coarseSpace,
                                                                  std::size_t chunkCount) noexcept;

// Solves y = A_c^-1 (Z^T residual) deterministically across thread counts, stores y in coarseSpace.coarseEulerVector,
// and returns the exact coarse inner product <Z^T residual, y> >= 0 for two-level PCG rho accumulation.
[[nodiscard]] double solveCoarseRigidPlateCorrection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     std::span<const TangentVector2D> residual,
                                                     RigidPlateCoarseSpace& coarseSpace, std::size_t chunkSize,
                                                     core::WorkQueue* workQueue);

// Adds the coarse rigid-body field Z * y onto targetField (east += y.north, north -= y.east) in deterministic chunks.
void addCoarseRigidPlateProlongation(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                     const RigidPlateCoarseSpace& coarseSpace, std::span<TangentVector2D> targetField,
                                     std::size_t chunkSize, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnFracture
