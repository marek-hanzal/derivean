#pragma once

namespace derivean::simulation::ultramaficFracture {

// Kolawole, Ngoma & Olorode (2025), untreated Y0 sample. Table 1, Table 2 and section 4.3.
inline constexpr double untreatedYoungModulusPascals = 46.36e9;
inline constexpr double untreatedShearDominatedToughnessPascalRootMeters = 7.402e6;
inline constexpr double untreatedPoissonRatio = 0.33;
inline constexpr double untreatedShearModulusPascals =
    untreatedYoungModulusPascals / (2.0 * (1.0 + untreatedPoissonRatio));

// Plane-stress equivalence for the laboratory surrogate. See the shear bond fracture credits.
inline constexpr double untreatedShearFractureEnergyJoulesPerSquareMeter =
    untreatedShearDominatedToughnessPascalRootMeters * untreatedShearDominatedToughnessPascalRootMeters /
    untreatedYoungModulusPascals;

} // namespace derivean::simulation::ultramaficFracture
