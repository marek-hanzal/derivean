#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

// Assembles canonical CSR pressure-projection adjacency (ascending neighbor order per row) and RHS in O(F)
// without per-row heap allocations.
void assemblePressureProjectionOperator(ConvectionNetwork& network, double gaugeRegularization,
                                        core::WorkQueue* workQueue = nullptr);

// Symmetric positive definite Symmetric Successive Over-Relaxation (SSOR) preconditioner for the 3D
// spherical-shell pressure-projection Laplacian. Preconditions both radial and lateral couplings
// simultaneously in canonical cell order for 100% bitwise determinism.
struct ColumnPressurePreconditioner {
    double relaxationFactor = 1.25;
    std::vector<double> inverseDiagonals;
    std::vector<std::size_t> lowerTriangleEnds;
};

[[nodiscard]] std::expected<ColumnPressurePreconditioner, std::string> factorColumnPressurePreconditioner(
    const ConvectionNetwork& network);

void applyColumnPressurePreconditioner(const ConvectionNetwork& network,
                                       const ColumnPressurePreconditioner& preconditioner,
                                       std::span<const double> inputVector, std::span<double> outputVector) noexcept;

} // namespace derivean::simulation::mantleConvection
