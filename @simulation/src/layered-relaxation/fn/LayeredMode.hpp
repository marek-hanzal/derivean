#pragma once

#include "layered-relaxation/schema/LayeredMode.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

// Eliminate the shear tractions of the two biharmonic solutions (Bertin
// et al., Appendix B). Replace the lower wall by decay at infinite depth.
// The relief contract derives the symmetric mobility of the two cuts.
[[nodiscard]] inline LayeredMode layeredMode(double scaledDepth) {
    const double sine = std::sinh(scaledDepth);
    const double cosine = std::cosh(scaledDepth);
    // At kD = 1/64 subtracting the leading terms loses up to 15 bits.
    // For kD <= 1 the next term of sinh(t) - t is at most t^21/21!.
    double excessSine = sine - scaledDepth;
    if (scaledDepth <= 1.) {
        const double square = scaledDepth * scaledDepth;
        double term = scaledDepth * square / 6.;
        excessSine = term;
        for (int power = 5; power <= 19; power += 2) {
            term *= square / (power * (power - 1));
            excessSine += term;
        }
    }
    const double halfSine = std::sinh(0.5 * scaledDepth);
    const double excessCosine = 2. * halfSine * halfSine;
    const double common = (1. + scaledDepth) * std::exp(-scaledDepth);
    return {.basalShare = common,
            .freeDenominator = excessSine * (sine + scaledDepth),
            .mixedDenominator = 2. * cosine * sine,
            .rigidDenominator = cosine * cosine + scaledDepth * scaledDepth,
            .freeUpper = excessCosine * excessSine,
            .mixedUpper = cosine * excessCosine + sine * excessSine,
            .rigidUpper = cosine * excessSine + scaledDepth * excessCosine,
            .freeBasal = sine + scaledDepth * cosine,
            .mixedBasal = cosine + scaledDepth * sine,
            .mixedBasalExcess =
                0.5 * (excessCosine * excessCosine + excessSine * excessSine + scaledDepth * scaledDepth)};
}

// Effective viscosities multiply the half-space time constants. Normalize
// both inputs before forming any products. In particular a molten substrate
// cannot relax the surface as though the overlying viscous layer were absent.
[[nodiscard]] inline double effectiveViscositySum(const LayeredMode& mode, NormalStock stock, double upperViscositySum,
                                                  double basalViscositySum) {
    if (upperViscositySum == basalViscositySum) {
        return upperViscositySum;
    }
    const double scale = std::max(upperViscositySum, basalViscositySum);
    const double upper = upperViscositySum / scale;
    const double basal = basalViscositySum / scale;
    const double mixed = upper * basal;
    const double denominator =
        mode.freeDenominator * upper * upper + mode.mixedDenominator * mixed + mode.rigidDenominator * basal * basal;
    if (stock == NormalStock::Basal) {
        const double response = mode.freeBasal * upper + mode.mixedBasal * basal;
        return scale * (mode.basalShare * denominator / response);
    }
    const double response = mode.freeUpper * upper * upper + mode.mixedUpper * mixed + mode.rigidUpper * basal * basal;
    return upperViscositySum * ((1. - mode.basalShare) * denominator / response);
}

} // namespace derivean::simulation::planet
