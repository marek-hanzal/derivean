#include "buoyancy-load/fn/SphericalTraction.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

double meanDecay(double span) {
    return span == 0. ? 1. : -std::expm1(-span) / span;
}

// (meanDecay(first) - meanDecay(second)) / (second - first). Shifting the
// exponential by the smaller argument also covers coinciding arguments.
// Near zero use the divided series, including its limit 1/2 at (0, 0).
double decayDifference(double first, double second) {
    const double lower = std::min(first, second);
    const double upper = std::max(first, second);
    if (upper > 0.5) {
        return (meanDecay(lower) - std::exp(-lower) * meanDecay(upper - lower)) / upper;
    }

    // Order n contributes sum(first^j second^(n-j)) * (-1)^n / (n+2)!.
    // The first omitted term is bounded by 17 / (2^16 * 18!).
    double powerSum = 1.;
    double firstPower = 1.;
    double coefficient = 0.5;
    double result = coefficient;
    for (unsigned order = 1; order <= 15; ++order) {
        firstPower *= first;
        powerSum = powerSum * second + firstPower;
        coefficient /= -static_cast<double>(order + 2);
        result += coefficient * powerSum;
    }
    return result;
}

double logarithmicSpan(double innerRadiusMeters, double outerRadiusMeters) {
    return std::log1p((outerRadiusMeters - innerRadiusMeters) / innerRadiusMeters);
}

} // namespace

std::optional<double> sphericalTractionDepthMeters(double innerRadiusMeters, double outerRadiusMeters,
                                                   double coreRadiusMeters, double basalRadiusMeters,
                                                   double angularWaveNumber) {
    if (!(coreRadiusMeters > 0. && coreRadiusMeters < basalRadiusMeters && coreRadiusMeters <= innerRadiusMeters &&
          innerRadiusMeters <= outerRadiusMeters && outerRadiusMeters <= basalRadiusMeters) ||
        !std::isfinite(basalRadiusMeters) || !(angularWaveNumber >= 0. && angularWaveNumber <= 110.)) {
        return {};
    }
    if (innerRadiusMeters == outerRadiusMeters) {
        return 0.;
    }

    // Kramer, Davies & Wilson (2021), (28), (37)-(39). In log radius t = log(r/C)
    // the four radial powers form two pairs. Each pair vanishes at C and has
    // unit speed at B: sqrt(B/r) sinh(order*t) / sinh(order*log(B/C)).
    const double below = logarithmicSpan(coreRadiusMeters, innerRadiusMeters);
    const double span = logarithmicSpan(innerRadiusMeters, outerRadiusMeters);
    const double above = logarithmicSpan(outerRadiusMeters, basalRadiusMeters);
    const double shell = below + span + above;
    const auto integratedPair = [&](double order) {
        // Reciprocal work (Squires et al., A4) includes (r/B)^2 and dr = r dt.
        // Factor the growing exponential at the outer edge. Split the remaining
        // 1-exp(-2*order*t) at the inner edge before integrating, so a thin
        // interval touching C and the logarithmic mode at order zero stay regular.
        const double decay = 2.5 + order;
        const double offset = 2. * order * below;
        const double initial = below * meanDecay(offset) * meanDecay(decay * span);
        const double growth = std::exp(-offset) * span * decayDifference(2. * order * span, decay * span);
        return std::exp(-decay * above) * (initial + growth) / (shell * meanDecay(2. * order * shell));
    };

    // Free slip (Ballmer et al., 2017) applied to the spherical shell.
    // With D = r d/dr, tangential traction is proportional to
    // (D^2 + D + degree*(degree+1) - 2) times radial speed. Each pair
    // has a single traction multiplier. Cancel them at B without setting
    // radial speed to zero there.
    const double degree = angularWaveNumber * (angularWaveNumber / (std::hypot(angularWaveNumber, 0.5) + 0.5));
    const double fraction = degree * (degree + 2.) / (2. * degree + 1.);
    const double first = integratedPair(std::abs(degree - 0.5));
    const double second = integratedPair(degree + 1.5);
    const double depthMeters = basalRadiusMeters * (span * std::fma(fraction, first - second, second));
    if (!(depthMeters > 0.) || !std::isfinite(depthMeters)) {
        return {};
    }
    return depthMeters;
}

} // namespace derivean::simulation::planet
