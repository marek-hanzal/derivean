#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Bitwise-deterministic inner product identical across single-threaded and WorkQueue execution.
[[nodiscard]] double computeDeterministicInnerProduct(std::span<const double> leftVector,
                                                      std::span<const double> rightVector,
                                                      std::vector<double>& blockSumsScratch,
                                                      core::WorkQueue* workQueue = nullptr);

// Parallel bitwise-deterministic 2x2-block sparse matrix-vector product on the spherical Voronoi surface.
void multiplyTangentBlockOperator(const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                  std::span<const double> inputVector, std::span<double> outputVector,
                                  core::WorkQueue* workQueue = nullptr);

// Computes Tackley (2000) plateness (1 - f80) and rigid plate interior area fraction (< 0.5 mean strain rate).
void computePlatenessMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             std::span<const float> strainRateInvariants, double& platenessMetricOut,
                             double& rigidInteriorAreaFractionOut);

} // namespace derivean::simulation::crustalSurface
