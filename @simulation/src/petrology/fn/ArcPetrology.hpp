#pragma once

#include "petrology/constant/Crust.hpp"

namespace derivean::petrology {

// Katz et al. (2003), Table 2 & Eqs. 16-18, credits/planet.md: shared hydrous peridotite
// water partition coefficient, melt water saturation (wt% H2O), and solidus depression (K).
inline constexpr double PeridotiteWaterPartition = 0.01;
double hydrousPeridotiteWaterSatWtPercent(double pressurePa);
double hydrousPeridotiteSolidusShiftK(double meltWaterWtPercent);

struct PeridotiteMeltingCurve {
    double solidus;
    double lherzoliteSpan;
    double cpxOut;
    double liquidus;
    double cpxOutFraction;
};

// Katz's dry equilibrium curve. Pressure is in Pa and temperatures in K.
PeridotiteMeltingCurve dryPeridotiteCurve(double pressurePa);
double equilibriumPeridotiteMeltFraction(const PeridotiteMeltingCurve& curve, double kelvin);

// Refractory solidus shift from mantle basalt depletion (Nielsen & Hopper 2004, credits/planet.md).
double peridotiteDepletionShiftK(double basaltFraction);

struct HydrousMantleMelt {
    double dry{};
    double wet{};
};

// Equilibrium dry and hydrous peridotite melt mass fractions (Katz et al. 2003).
HydrousMantleMelt hydrousMantleMelting(double pressurePa, double kelvin, double bulkWaterMassFraction,
                                       double basaltFraction = PrimordialBasaltFraction);

// Increase in equilibrium peridotite melt mass fraction from local wedge water.
double hydrousMantleMeltEnhancement(double pressurePa, double kelvin, double bulkWaterMassFraction,
                                    double basaltFraction = PrimordialBasaltFraction);

} // namespace derivean::petrology
