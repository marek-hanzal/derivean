#pragma once

namespace derivean::sim {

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

// Increase in equilibrium peridotite melt mass fraction from local wedge water.
double hydrousMantleMeltEnhancement(double pressurePa, double kelvin, double bulkWaterMassFraction);

} // namespace derivean::sim
