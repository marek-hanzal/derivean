#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

enum class PlateMotionTerminationStatus : std::uint8_t {
    exactZeroResidual = 0U,
    toleranceConverged = 1U,
    iterationLimitReached = 2U,
    numericalBreakdown = 3U,
};

struct PlateMotionSolveSummary {
    double platenessMetric = 0.0;
    double rigidInteriorAreaFraction = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double finalRelativeNonlinearResidual = 0.0;
    double finalActiveTriangleStrainRateRelativeChange = 0.0;
    std::uint32_t picardIterationsCompleted = 0U;
    std::uint32_t totalLinearSolverIterations = 0U;
    // Number of complete multigrid hierarchy rebuilds performed after the initial Picard 0 build.
    std::uint32_t preconditionerRebuildCount = 0U;
    std::uint32_t nonPositivePreconditionerEventCount = 0U;
    PlateMotionTerminationStatus terminationStatus = PlateMotionTerminationStatus::iterationLimitReached;
    bool solverConverged = false;
    bool solverFailed = false;
};

// Solves the 2D spherical visco-plastic thin viscous sheet plate force balance
//   div_s(2 H eta_eff eps_dot) - beta * (v - v_mantle) + f_GPE + f_slab = 0
// on L_surface using Picard visco-plasticity, geometric multigrid preconditioned Conjugate Gradient,
// and continuous Bercovici & Ricard (2014) plastic-work damage evolution with Arrhenius thermal healing.
[[nodiscard]] std::expected<PlateMotionSolveSummary, std::string> solveViscoPlasticPlateMotion(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ThinShellCellInputs& inputs,
    double durationSeconds, const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
    std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
