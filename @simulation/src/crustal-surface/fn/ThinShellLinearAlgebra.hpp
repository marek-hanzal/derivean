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

// Fused parallel 2x2-block SpMV and bitwise-deterministic inner product dot(inputVector, A * inputVector)
// executed in one WorkQueue barrier to eliminate redundant vector reads and barrier latency in PCG.
[[nodiscard]] double multiplyTangentBlockOperatorAndInnerProduct(
    const sphericalMultigrid::TangentBlockMatrixView& matrix, std::span<const double> inputVector,
    std::span<double> outputVector, std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue = nullptr);

// Fused parallel initial residual r = rightHandSide - A * velocity and deterministic squared residual norm ||r||^2.
[[nodiscard]] double computeTangentBlockResidualAndNormSquared(const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                                               std::span<const double> velocityVector,
                                                               std::span<const double> rightHandSideVector,
                                                               std::span<double> residualVectorOut,
                                                               std::vector<double>& blockSumsScratch,
                                                               core::WorkQueue* workQueue = nullptr);

// Fused parallel Picard relaxation velocity = 0.75 * velocity + 0.25 * previousVelocity with deterministic
// squared step-delta and velocity norms in one WorkQueue barrier.
void relaxPlateVelocityAndComputeNorms(std::span<const double> previousVelocity, std::span<double> velocityInOut,
                                       std::vector<double>& blockSumsScratch, double& deltaSquaredOut,
                                       double& velocitySquaredOut, core::WorkQueue* workQueue = nullptr);

// Computes Tackley (2000) plateness (1 - f80) and rigid plate interior area fraction (< 0.5 mean strain rate).
void computePlatenessMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             std::span<const float> strainRateInvariants, double& platenessMetricOut,
                             double& rigidInteriorAreaFractionOut);

} // namespace derivean::simulation::crustalSurface
