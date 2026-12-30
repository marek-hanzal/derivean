#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Converged unified visco-plastic thin-viscous-sheet plate velocity field and per-edge stress/strain diagnostics.
struct PlateVelocitySolveOutput {
    std::vector<core::Vector3Double> plateVelocity3dMetersPerSecond;
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeConvergenceMetersPerSecond;
    std::vector<double> edgeTectonicStrainRatePerSecond;
    std::vector<double> edgePlasticStrainRatePerSecond;
    std::vector<double> edgeYieldFraction;
    std::vector<double> edgeRiftOpeningFactor;
    std::vector<double> edgeEffectiveStressPascals;
    std::uint32_t solverIterations = 0U;
    std::uint32_t picardIterations = 0U;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    double maximumTensileStressPascals = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double maximumCellFluxRatePerSecond = 0.0;
};

} // namespace derivean::simulation::columnTectonics
