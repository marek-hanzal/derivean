#pragma once

#include "layered-relaxation/schema/LayeredMode.hpp"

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
    return {.freeDenominator = excessSine * (sine + scaledDepth),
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

} // namespace derivean::simulation::planet
