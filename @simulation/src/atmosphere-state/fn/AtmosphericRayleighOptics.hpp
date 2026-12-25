#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"

#include <algorithm>

namespace derivean::simulation::atmosphereState {

// Composition-weighted molecular Rayleigh scattering cross-section ratio relative to Earth reference N2 air at 532 nm
// (Sneep & Ubachs 2005; Harvey, Gallagher & Levelt Sengers 1998; docs/credits.md).
[[nodiscard]] inline double computeRelativeRayleighCrossSection(double nitrogenMoleFraction,
                                                                double carbonDioxideMoleFraction,
                                                                double waterVaporMoleFraction,
                                                                double silicateVaporMoleFraction,
                                                                double oxygenMoleFraction = 0.0) noexcept {
    return nitrogenMoleFraction * nitrogenRelativeRayleighCrossSection +
           carbonDioxideMoleFraction * carbonDioxideRelativeRayleighCrossSection +
           waterVaporMoleFraction * waterVaporRelativeRayleighCrossSection +
           silicateVaporMoleFraction * silicateVaporRelativeRayleighCrossSection +
           oxygenMoleFraction * oxygenRelativeRayleighCrossSection;
}

// Column molecular number density ratio N_col / N_col,Earth = (P / P_0) * (g_Earth / g) * (mu_Earth / mu) from
// hydrostatic column balance.
[[nodiscard]] inline double computeRayleighColumnNumberRatio(double totalPressurePascals,
                                                             double surfaceGravityMetersPerSecondSquared,
                                                             double meanMolarMassKilogramsPerMole) noexcept {
    const double pressureScale = totalPressurePascals / standardAtmospherePascals;
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    return pressureScale * (earthReferenceSurfaceGravityMetersPerSecondSquared / gravity) *
           (earthReferenceAirMolarMassKilogramsPerMole / std::max(meanMolarMassKilogramsPerMole, 0.002));
}

// Dimensionless Rayleigh optical-depth multiplier relative to 1-bar Earth reference air, shared identically between
// CPU radiative transfer and GPU atmospheric limb/sky scattering optics.
[[nodiscard]] inline double computeRayleighColumnMultiplier(
    double totalPressurePascals, double surfaceGravityMetersPerSecondSquared, double meanMolarMassKilogramsPerMole,
    double nitrogenMoleFraction, double carbonDioxideMoleFraction, double waterVaporMoleFraction,
    double silicateVaporMoleFraction, double oxygenMoleFraction = 0.0) noexcept {
    return std::max(0.0, computeRayleighColumnNumberRatio(totalPressurePascals, surfaceGravityMetersPerSecondSquared,
                                                          meanMolarMassKilogramsPerMole) *
                             computeRelativeRayleighCrossSection(nitrogenMoleFraction, carbonDioxideMoleFraction,
                                                                 waterVaporMoleFraction, silicateVaporMoleFraction,
                                                                 oxygenMoleFraction));
}

} // namespace derivean::simulation::atmosphereState
