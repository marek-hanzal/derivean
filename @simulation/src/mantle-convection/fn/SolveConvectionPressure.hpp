#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"

#include <cstdint>
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

struct PressureProjectionSummary {
    std::uint32_t solverIterations = 0U;
    double relativeDivergenceResidual = 0.0;
    double maximumFaceVelocityMetersPerSecond = 0.0;
    double meanUpperMantleVelocityMetersPerSecond = 0.0;
    bool hasNonZeroFlow = false;
};

// Solves the strictly diagonally dominant SPD discrete Poisson system for dynamic pressure anomaly
// using deterministic Jacobi-preconditioned Conjugate Gradient, then recovers divergence-free 3D
// face volume fluxes across all radial and lateral faces. Bitwise identical across thread counts.
[[nodiscard]] std::expected<PressureProjectionSummary, std::string> solveConvectionPressureProjection(
    ConvectionNetwork& network, const MantleConvectionConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::mantleConvection
