#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

namespace derivean::simulation::surfaceFlow {

[[nodiscard]] double evaluateCellLiquidFraction(double temperatureKelvin, double solidusKelvin,
                                                double liquidusKelvin) noexcept;

// Specific internal energy [J/kg] of mobile matter with piecewise-linear latent heat across [solidus, liquidus].
[[nodiscard]] double computeCellSpecificInternalEnergyJoulesPerKilogram(const SurfaceFlowCellState& cell,
                                                                        double temperatureKelvin) noexcept;

// Exact closed-form inverse recovering temperature [K] and liquidMassFraction in [0, 1] from specific energy [J/kg].
void recoverCellTemperatureAndLiquidFraction(const SurfaceFlowCellState& cell,
                                             double specificInternalEnergyJoulesPerKilogram,
                                             double& temperatureKelvinOut, double& liquidMassFractionOut) noexcept;

// Safeguarded Newton-Raphson Backward-Euler energy balance for Stefan-Boltzmann radiation, solar absorption,
// and substrate conduction on one surface-flow cell.
[[nodiscard]] double solveImplicitCellTemperatureKelvin(const SurfaceFlowCellState& cell, double thermalMassKilograms,
                                                        double areaSquareMeters, double stepDurationSeconds,
                                                        double targetEnergyJoules, double spaceTemperatureKelvin,
                                                        double initialGuessKelvin) noexcept;

// Mass- and elevation-conserving phase transfer between mobileDepthMeters and bedElevationMeters
// (solidifying mobile ridges onto the bed and remelting accreted solid layers when reheated).
void applyConservativePhaseTransfer(SurfaceFlowCellState& cell, double areaSquareMeters, double stepDurationSeconds,
                                    const SurfaceFlowConfiguration& configuration,
                                    double& netSolidifiedVolumeOut) noexcept;

} // namespace derivean::simulation::surfaceFlow
