#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::radialMechanics {

[[nodiscard]] double computeSolidAngleWeightedMeanRadius(std::span<const double> surfaceRadiiMeters,
                                                         std::span<const double> solidAnglesSteradians) noexcept;

// Computes the Newtonian self-gravitational binding energy [J] of the spherical radial mass shells independently from
// the enclosed-mass shell structure (central uniform sphere -3/5 * G M_0^2 / R_0 plus radial shell midpoint binding).
[[nodiscard]] double computeSphericalShellGravitationalBindingEnergyJoules(
    const world::MaterialFields& fields) noexcept;

// Commits relaxed shell radii, centroids, and exact adiabatic thermal enthalpies while recording independently
// integrated thermodynamic work, mechanical P dV work, and independent gravitational binding energy change.
[[nodiscard]] std::expected<HydrostaticRelaxationSummary, std::string> finalizeHydrostaticFields(
    world::MaterialFields& fields, std::span<const double> solvedInternalEnergiesJoules,
    std::span<const double> independentAdiabaticWorkJoules, double mechanicalCompressionWorkJoules,
    double gravitationalBindingEnergyBeforeJoules, std::span<const double> previousSurfaceRadiiMeters,
    double meanSurfaceRadiusBeforeMeters, std::uint32_t iterationCount, std::uint64_t pressureCeilingClampCount,
    std::uint64_t gravityFloorClampCount, std::uint64_t adiabaticEnergyFloorClampCount);

} // namespace derivean::simulation::radialMechanics
