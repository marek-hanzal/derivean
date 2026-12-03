#pragma once

#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"

#include <span>

namespace derivean::petrology {

// Shallow limit of the deep compaction approximation (Ahrens & Schubert 1975).
inline constexpr double MaficReactionOnsetPa = 15'000.0 * BasaltDensity * physics::Gravity;
// Mass-conserving volume ratio of compacted eclogite relative to shallow basalt.
inline constexpr double EclogiteThicknessRatio = BasaltDensity / ResidualDensity;

// For repeated pressure samples at one temperature and hydration state.
struct MaficReactionCurve {
    int temperatureColumn;
    double temperatureWeight, hydrated, dryGate, wetGate, wetPressureShiftPa;
};

MaficReactionCurve maficReactionCurve(double kelvin, double hydratedFraction, bool shallowHydration);
double maficReactionFraction(double pressurePa, const MaficReactionCurve& curve);

// Attained contraction expressed as a fraction of the existing basalt mass.
// Pressure is total confinement. Hydration divides the stock into dry and
// mineral-bound end members. Shallow hydration selects the chlorite window.
double maficReactionFraction(double pressurePa, double kelvin, double hydratedFraction, bool shallowHydration);

// Garnet-granulite to eclogite pressure ramp (Green & Ringwood 1967; Ito & Kennedy 1971;
// Jull & Kelemen 2001) and grain-boundary fluid catalysis threshold (~0.15 wt% bulk H2O;
// Austrheim 1987; Rubie 1990; Ahrens & Schubert 1975, credits/planet.md).
inline constexpr double MaficGarnetOnsetPa = 1.15e9;
inline constexpr double MaficGarnetRampPa = 0.30e9;
inline constexpr double EclogiteCatalyticWaterFraction = 0.0015;

// Equilibrium Perple_X MORB density (kg/m³) at (pressurePa, kelvin) on the MantleDensity datum
// (Davies et al. 2024; Morgan et al. 2025, credits/planet.md).
double maficEquilibriumDensityKgM3(double pressurePa, double kelvin);

// Effective P-T-hydration-kinetics density (kg/m³) of buried mafic crust including the
// Petersen et al. (2021) wet pressure shift, Ahrens & Schubert (1975) kinetic gating,
// and the MaficGarnetOnsetPa..MaficGarnetRampPa transition ramp. Shared by
// SphereColumnLoad.cpp and SphereCrust.cpp so buoyant gabbro and wet amphibolite
// (<= MantleDensity) never founder as eclogite.
double maficEffectiveDensityKgM3(double pressurePa, double kelvin,
                                 double hydratedFraction, bool shallowHydration);

// Original basalt mass coordinates are linear between the profile endpoints.
// Blend the saturated depth average into each entering dry average on the burial grid.
void blendHydratedMaficDepth(double topPa, double basePa, double topK, double baseK,
                            double hydratedFraction, bool shallowHydration, double nearBurialPa,
                            double burialStepPa, std::span<double> averages);

} // namespace derivean::petrology
