#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

#include <span>

namespace derivean::simulation::secularThermal {

// Computes the mesh-independent macro convective overturning outer substep bound from planetary RMS
// horizontal mantle speed and Brinkman shear length. Cell-level monotone Courant stability and
// lateral diffusion stability are enforced internally by applyConservativeMantleTransport.
[[nodiscard]] double computeConvectiveOverturningSubstepLimitSeconds(const SecularThermalPlanetState& state) noexcept;

// Advances conservative two-layer spherical mantle enthalpy (and optional radiogenic HPE) transport with per-cell
// variable upper-mantle column masses over stepDeltaSeconds:
// 1. Mass-consistent 2-layer Boussinesq upwind advection (horizontal upper + opposing lower return + vertical),
// 2. Conservative Fourier + Prandtl eddy lateral diffusion across orthogonal SCVT edges,
// 3. Exact implicit 2nd-law pairwise vertical mixing (Fourier conduction + Rayleigh-Benard + magma-ocean mixing).
// Returns false on invalid/non-finite inputs or excessive advection stiffness without committing partial state.
[[nodiscard]] bool applyConservativeMantleTransport(
    const sphere::VoronoiSphereGrid& grid, const SecularThermalConfiguration& configuration, double stepDeltaSeconds,
    double rootMeanSquareMantleSpeedMetersPerSecond, std::span<const double> upperMantleColumnMasses,
    double referenceUpperMantleColumnMassKilogramsPerSquareMeter, double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut = {}, std::span<double> lowerMantleRadiogenicMassesInOut = {});

} // namespace derivean::simulation::secularThermal
