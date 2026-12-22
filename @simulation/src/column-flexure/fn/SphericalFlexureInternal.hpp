#pragma once

#include "column-flexure/schema/SphericalFlexureWorkspace.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnFlexure::detail {

[[nodiscard]] bool prepareSphericalFlexureSystem(
    const sphericalMultigrid::CompactScalarLaplacianGeometry& laplacianGeometry, std::uint32_t cellCount,
    std::size_t chunkSize, std::span<const double> flexuralRigidityNewtonMeters, double foundationStiffnessDensity,
    std::span<const double> rightHandSideNewtons, std::span<const double> membraneStiffnessNewtonsPerCubicMeter,
    bool useWarmStart, std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace,
    core::WorkQueue* workQueue, double& rightHandNormSquaredOutput);

} // namespace derivean::simulation::columnFlexure::detail
