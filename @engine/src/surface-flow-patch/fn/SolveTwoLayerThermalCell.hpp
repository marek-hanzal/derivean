#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

struct CoupledTwoLayerThermalResult {
    double bulkTemperatureKelvin = 0.0;
    double skinTemperatureKelvin = 0.0;
};

struct AmbientQuiescentSkinState {
    double referenceBulkTemperatureKelvin = 0.0;
    double quiescentSkinTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
};

// Returns the active radiative surface skin layer thickness [m] bounded smoothly to at most half the mobile depth.
[[nodiscard]] double computeRadiativeSkinThicknessMeters(double mobileDepthMeters) noexcept;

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
// with exact cancellation of internal bulk-to-skin heat exchange and Stefan-Boltzmann radiation at skin temperature.
[[nodiscard]] CoupledTwoLayerThermalResult solveCoupledTwoLayerCellTemperatures(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double bulkMassKilograms, double skinMassKilograms,
    double areaSquareMeters, double substepSeconds, double bulkInitialEnergyJoules, double skinInitialEnergyJoules,
    double exchangeConductanceWattsPerSquareMeterKelvin, double spaceTemperatureKelvin,
    double initialBulkTemperatureKelvin, double initialSkinTemperatureKelvin) noexcept;

// Solves the 0D quiescent baseline radiative skin temperature for distant molten regions at the patch session clock
// using the exact same coupled two-layer conductive-radiative law with zero kinematic tearing.
[[nodiscard]] AmbientQuiescentSkinState solveQuiescentAmbientSkinState(const LocalSurfaceFlowPatch& patch) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
