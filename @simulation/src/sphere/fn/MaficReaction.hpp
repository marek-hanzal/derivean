#pragma once

#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"

#include <span>

namespace derivean::sim {

// Shallow limit of the deep compaction approximation (Ahrens & Schubert 1975).
inline constexpr double MaficReactionOnsetPa = 15'000.0 * BasaltDensity * Gravity;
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

// Original basalt mass coordinates are linear between the profile endpoints.
// Blend the saturated depth average into each entering dry average on the burial grid.
void blendHydratedMaficDepth(double topPa, double basePa, double topK, double baseK,
                            double hydratedFraction, bool shallowHydration, double nearBurialPa,
                            double burialStepPa, std::span<double> averages);

} // namespace derivean::sim
