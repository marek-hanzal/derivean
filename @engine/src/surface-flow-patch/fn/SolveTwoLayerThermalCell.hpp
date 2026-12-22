#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/QuiescentAmbientOceanReference.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

struct CoupledTwoLayerThermalResult {
    double bulkTemperatureKelvin = 0.0;
    double skinTemperatureKelvin = 0.0;
};

struct AmbientQuiescentSkinState {
    double referenceBulkTemperatureKelvin = 0.0;
    double referenceInitialSkinTemperatureKelvin = 0.0;
    double quiescentSkinTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
};

// Returns effective top-of-atmosphere radiative emissivity attenuated by atmospheric greenhouse blanketing.
[[nodiscard]] inline double computeEffectiveRadiativeEmissivity(double surfaceEmissivity,
                                                                double greenhouseBlanketingFactor) noexcept {
    const double clampedEmissivity = std::max(0.0, surfaceEmissivity);
    if (!(clampedEmissivity > 0.0)) {
        return 0.0;
    }
    const double safeBlanketing =
        std::isfinite(greenhouseBlanketingFactor) ? std::max(greenhouseBlanketingFactor, 1.0) : 1.0;
    return safeBlanketing > 1.0 ? std::max(1.0e-5, clampedEmissivity / safeBlanketing) : clampedEmissivity;
}

// Returns the active radiative surface skin layer thickness [m] bounded smoothly to at most half the mobile depth.
[[nodiscard]] double computeRadiativeSkinThicknessMeters(double mobileDepthMeters) noexcept;

// Precomputes per-cell centered east and south velocities [m/s] across [beginRow, endRow) for one tile
// so kinematic shear-strain evaluation avoids redundant per-neighbor discharge averages and depth divisions.
void precomputeTileRowStripAxisVelocitiesMetersPerSecond(
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
    std::span<const double> tileDischargesSquareMetersPerSecond, std::uint32_t gridSideCells, std::uint32_t beginRow,
    std::uint32_t endRow, std::span<double> eastVelocitiesOut, std::span<double> southVelocitiesOut) noexcept;

// Evaluates local physical crust-tearing upwelling renewal rate [1/s] using precomputed tile axis velocities.
[[nodiscard]] double evaluateTileCellKinematicSkinRenewalRateFromPrecomputedVelocities(
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
    std::span<const double> tileDischargesSquareMetersPerSecond, std::span<const double> tileEastVelocities,
    std::span<const double> tileSouthVelocities, std::uint32_t gridSideCells, double cellSpacingMeters,
    std::uint32_t row, std::uint32_t column, double preStepSurfaceElevationMeters, double substepSeconds) noexcept;

// Evaluates local physical crust-tearing upwelling renewal rate [1/s] from explicit tile cell and edge buffers.
[[nodiscard]] double evaluateTileCellKinematicSkinRenewalRatePerSecond(
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
    std::span<const double> tileDischargesSquareMetersPerSecond, std::uint32_t gridSideCells, double cellSpacingMeters,
    std::uint32_t row, std::uint32_t column, double preStepSurfaceElevationMeters, double substepSeconds) noexcept;

// Evaluates local physical crust-tearing upwelling renewal rate [1/s] strictly from real staggered fluid kinematics:
// positive velocity divergence, excess viscoelastic shear strain rate, and active vertical wave-front motion.
[[nodiscard]] double evaluateCellKinematicSkinRenewalRatePerSecond(const LocalSurfaceFlowPatch& patch,
                                                                   std::uint32_t row, std::uint32_t column,
                                                                   double preStepSurfaceElevationMeters,
                                                                   double substepSeconds) noexcept;

// Solves the coupled implicit Backward-Euler two-layer energy balance (bulk magma + upper radiative skin)
// with exact cancellation of internal bulk-to-skin heat exchange and greenhouse-blanketed Stefan-Boltzmann radiation.
[[nodiscard]] CoupledTwoLayerThermalResult solveCoupledTwoLayerCellTemperatures(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double bulkMassKilograms, double skinMassKilograms,
    double areaSquareMeters, double substepSeconds, double bulkInitialEnergyJoules, double skinInitialEnergyJoules,
    double exchangeConductanceWattsPerSquareMeterKelvin, double spaceTemperatureKelvin,
    double initialBulkTemperatureKelvin, double initialSkinTemperatureKelvin,
    double greenhouseBlanketingFactor = 1.0) noexcept;

// Extracts the immutable t = 0 molten ocean column reference from an initialized active tile.
[[nodiscard]] QuiescentAmbientOceanReference buildQuiescentAmbientOceanReference(
    const LocalSurfaceFlowPatch& patch) noexcept;

// Evaluates the deterministic 0D quiescent two-layer radiative-conductive cooling ODE at elapsedSeconds
// strictly monotonically with zero feedback from local wave tearing. Updates the incremental cache on reference.
[[nodiscard]] AmbientQuiescentSkinState solveQuiescentAmbientSkinStateIncremental(
    QuiescentAmbientOceanReference& reference, double elapsedSeconds, std::uint64_t canonicalSubsteps = 0U) noexcept;

// Stateless overload solving the exact same deterministic 0D quiescent cooling ODE without mutating reference.
[[nodiscard]] AmbientQuiescentSkinState solveQuiescentAmbientSkinStateAtElapsedSeconds(
    const QuiescentAmbientOceanReference& reference, double elapsedSeconds,
    std::uint64_t canonicalSubsteps = 0U) noexcept;

// Solves the 0D quiescent baseline radiative skin temperature for distant molten regions at the patch session clock
// using the exact same coupled two-layer conductive-radiative law with zero kinematic tearing.
[[nodiscard]] AmbientQuiescentSkinState solveQuiescentAmbientSkinState(const LocalSurfaceFlowPatch& patch) noexcept;

// Returns the deterministic 0D quiescent skin-to-bulk temperature ratio in [0, 1] for incoming open-ocean inflow.
[[nodiscard]] double evaluateQuiescentAmbientSkinRatio(LocalSurfaceFlowPatch& patch, double elapsedSeconds,
                                                       std::uint64_t canonicalSubsteps = 0U) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
