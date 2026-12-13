#pragma once

#include "buoyancy-load/fn/BuoyancyLoad.hpp"
#include "buoyancy-load/schema/LoadProjection.hpp"

#include <cmath>

namespace derivean::simulation::planet {

// (sinh(t)-t)/t. For |t| <= 1 the first omitted term is at most 1/21!.
inline double relativeSineExcess(double argument) {
    if (argument > 1.) {
        return std::sinh(argument) / argument - 1.;
    }
    const double square = argument * argument;
    double term = square / 6.;
    double result = term;
    for (unsigned power = 5; power <= 19; power += 2) {
        term *= square / (power * (power - 1));
        result += term;
    }
    return result;
}

// Integral from 0 to 1 of u exp(-span u) du. Integrate the series near
// zero to avoid subtracting two terms of order 1/span.
inline double firstDepthMoment(double span) {
    if (span > 1.) {
        return (-std::expm1(-span) / span - std::exp(-span)) / span;
    }
    double term = 1.;
    double result = 0.5;
    for (unsigned power = 1; power <= 19; ++power) {
        term *= -span / power;
        result += term / (power + 2);
    }
    return result;
}

// Lorentz reciprocal work with continuous tangential velocity and stress
// at the base (relief contract). Divide the denominator by (kD)^2 first
// so the response to a constant acceleration has a regular limit.
inline LoadProjection loadProjection(double lidMeters, double waveNumberPerMeter, double topDepthMeters,
                                     double thicknessMeters, double densityKilogramsPerCubicMeter) {
    const double scaled = waveNumberPerMeter * lidMeters;
    const double cosine = std::cosh(scaled);
    const double sineExcess = relativeSineExcess(scaled);
    const double sineRatio = 1. + sineExcess;
    const double halfRatio = 1. + relativeSineExcess(0.5 * scaled);
    const double cosineFactor = 0.5 * halfRatio * halfRatio;
    const double mixed = scaled == 0. ? 0. : relativeSineExcess(2. * scaled) / scaled;
    LoadProjection result{.freeDenominator = sineRatio * sineRatio, .mixedDenominator = mixed};
    const double massPerArea = thicknessMeters * densityKilogramsPerCubicMeter;
    if (topDepthMeters == 0.) {
        const double excessRatio = scaled == 0. ? 0. : sineExcess / scaled;
        const double free = massPerArea * cosineFactor * (2. * sineRatio - 1.);
        const double common = scaled * cosineFactor * cosineFactor;
        result.surface = free;
        result.base = free;
        result.mixedSurface = massPerArea * (common + sineExcess * excessRatio);
        result.mixedBase = massPerArea * (common + sineRatio * excessRatio);
    } else {
        const double below = topDepthMeters - lidMeters;
        const double span = waveNumberPerMeter * thicknessMeters;
        const double mean = span == 0. ? 1. : -std::expm1(-span) / span;
        const double tangent = massPerArea * std::exp(-waveNumberPerMeter * below) *
                               (below * mean + thicknessMeters * firstDepthMoment(span)) / lidMeters;
        result.surface = -cosine * tangent;
        result.base = tangent;
        result.normal = densityKilogramsPerCubicMeter * buoyancyDepthMeters(below, thicknessMeters, waveNumberPerMeter);
    }
    return result;
}

} // namespace derivean::simulation::planet
