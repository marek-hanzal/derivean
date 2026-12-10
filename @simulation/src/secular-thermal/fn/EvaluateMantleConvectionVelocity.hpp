#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::simulation::secularThermal {

// Arrhenius solid-state mantle dynamic viscosity (Solomatov 1995; Korenaga 2008; Mitrovica & Forte 2004).
[[nodiscard]] inline double computeMantleDynamicViscosityPascalSeconds(
    double mantlePotentialTemperatureKelvin) noexcept {
    const double clampedTemperature = std::max(minimumPhysicalTemperatureKelvin, mantlePotentialTemperatureKelvin);
    const double activationExponent =
        std::clamp(mantleActivationTemperatureKelvin *
                       (1.0 / clampedTemperature - 1.0 / solidMantleReferencePotentialTemperatureKelvin),
                   -20.0, 20.0);
    return std::clamp(mantleReferenceDynamicViscosityPascalSeconds * std::exp(activationExponent),
                      mantleMinimumConvectiveViscosityPascalSeconds, mantleMaximumConvectiveViscosityPascalSeconds);
}

// Single-owner Poiseuille/Stokes normal horizontal velocity across an orthogonal SCVT edge
// using harmonic-mean mobility (arithmetic-mean dynamic viscosity, Patankar 1980).
// Positive velocity flows from firstCellIndex toward secondCellIndex.
[[nodiscard]] inline double computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
    double firstPotentialPascals, double secondPotentialPascals, double firstViscosityPascalSeconds,
    double secondViscosityPascalSeconds, double inverseCenterDistancePerMeter) noexcept {
    if (inverseCenterDistancePerMeter <= 0.0) {
        return 0.0;
    }
    const double effectiveEdgeViscosity = 0.5 * (firstViscosityPascalSeconds + secondViscosityPascalSeconds);
    if (effectiveEdgeViscosity <= 0.0) {
        return 0.0;
    }
    constexpr double poiseuilleGeometryFactor = (upperMantleThicknessMeters * upperMantleThicknessMeters) / 12.0;
    return (poiseuilleGeometryFactor / effectiveEdgeViscosity) * (firstPotentialPascals - secondPotentialPascals) *
           inverseCenterDistancePerMeter;
}

// Single-owner RMS speed reduction shared bit-identically by velocity evaluation and planet summary
// so diagnostic summaries never shift canonical substep decisions by even 1 ULP.
[[nodiscard]] inline double computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(
    double speedSquaredAreaSum, double totalSurfaceAreaSquareMeters) noexcept {
    if (totalSurfaceAreaSquareMeters <= 0.0 || speedSquaredAreaSum <= 0.0) {
        return 0.0;
    }
    return std::sqrt(speedSquaredAreaSum / totalSurfaceAreaSquareMeters);
}

// Prandtl mixing-length sub-grid convective eddy thermal diffusivity (vanishes identically at zero flow).
[[nodiscard]] inline double computeMantleEddyLateralDiffusivitySquareMetersPerSecond(
    double rootMeanSquareMantleSpeedMetersPerSecond, bool enableMantleConvection,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!enableMantleConvection || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared <= 0.0 || !std::isfinite(rootMeanSquareMantleSpeedMetersPerSecond) ||
        rootMeanSquareMantleSpeedMetersPerSecond <= 0.0) {
        return 0.0;
    }
    return mantleEddyDiffusivityMixingCoefficient * rootMeanSquareMantleSpeedMetersPerSecond *
           upperMantleThicknessMeters;
}

// Combined effective lateral diffusivity (molecular + Prandtl eddy).
[[nodiscard]] inline double computeMantleEffectiveLateralDiffusivitySquareMetersPerSecond(
    double rootMeanSquareMantleSpeedMetersPerSecond, bool enableMantleConvection,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    return mantleMolecularThermalDiffusivitySquareMetersPerSecond +
           computeMantleEddyLateralDiffusivitySquareMetersPerSecond(
               rootMeanSquareMantleSpeedMetersPerSecond, enableMantleConvection, surfaceGravityMetersPerSecondSquared);
}

// Solves the candidate spherical Brinkman pressure potential into workspace.helmholtzSolution without mutating state.
[[nodiscard]] bool evaluateCandidateMantleConvectionPotential(
    const sphere::VoronoiSphereGrid& grid, const SecularThermalConfiguration& configuration,
    std::span<const double> upperMantleTemperaturesKelvin, std::span<const double> lowerMantleTemperaturesKelvin,
    std::span<const double> initialConvectionPotentialsPascals, MantleConvectionWorkspace& workspace,
    bool& hasActiveFlowOut);

// Reconstructs Arrhenius viscosities and SCVT convection velocities into candidateCells from a matching preceding
// evaluateCandidateMantleConvectionPotential call without mutating any committed planet state.
void reconstructMantleConvectionVelocityField(const sphere::VoronoiSphereGrid& grid,
                                              const MantleConvectionWorkspace& workspace, bool hasActiveFlow,
                                              std::span<SecularThermalCellState> candidateCells,
                                              double& rootMeanSquareSpeedMetersPerSecondOut,
                                              double& maximumSpeedMetersPerSecondOut) noexcept;

// Commits Arrhenius viscosities and reconstructed SCVT convection velocities from a matching preceding
// evaluateCandidateMantleConvectionPotential call on the same *state.grid and workspace.
void commitMantleConvectionVelocityField(SecularThermalPlanetState& state, const MantleConvectionWorkspace& workspace,
                                         bool hasActiveFlow) noexcept;

// Atomically solves the spherical Brinkman velocity field and updates state viscosities/velocities only on convergence.
[[nodiscard]] bool solveMantleConvectionVelocityField(SecularThermalPlanetState& state,
                                                      MantleConvectionWorkspace& workspace);

} // namespace derivean::simulation::secularThermal
